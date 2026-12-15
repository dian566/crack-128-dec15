#!/usr/bin/env python3
"""Crack 128 Big Numbers: fastest Python factorer.

Input (stdin):  N, then N integers X with 2 <= X < 2**62.
Output: N lines; each line holds the prime factors of X in
non-decreasing order, separated by single spaces.

Method, in the order it is applied to each X:
  1. Trial division by every prime <= 10000, done as one gcd against
     the primorial (product of those primes) plus a short extraction
     loop only when that gcd is nontrivial.  The gcd runs in C, so
     stripping small factors costs ~10 microseconds per number.
  2. A short Fermat search, which cracks semiprimes whose factors
     sit close together (and perfect squares) almost instantly.
  3. Deterministic Miller-Rabin for < 2**64 (Sinclair's base set),
     so primality is proven, never guessed.
  4. Pollard-Brent rho with batch gcd for whatever composite
     remains.  Seeds are fixed constants, so output is byte-identical
     between runs.  Results are cached, so duplicate inputs are free.

If stdin is empty but an /input directory exists (file-based
harness), each /input/<name>.in is factored into /output/<name>.out
instead.
"""

import sys
from math import gcd, isqrt

# ---------------------------------------------------------------- sieve

def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(limit + 1) if flags[i]]


_SMALL_PRIMES = _sieve(10000)

# Primorial in chunks: one root gcd tells us whether any small factor
# exists at all; chunk gcds then localise it to <=256 primes to test.
_CHUNKS = []
for _start in range(0, len(_SMALL_PRIMES), 256):
    _group = _SMALL_PRIMES[_start : _start + 256]
    _prod = 1
    for _p in _group:
        _prod *= _p
    _CHUNKS.append((_prod, _group))
_PRIMORIAL = 1
for _prod, _group in _CHUNKS:
    _PRIMORIAL *= _prod


def _strip_small(n, out):
    """Divide every prime factor <= 10000 out of n, appending to out."""
    if gcd(n, _PRIMORIAL) == 1:
        return n
    for prod, group in _CHUNKS:
        if n == 1:
            break
        if gcd(n, prod) == 1:
            continue
        for p in group:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    return n


# ------------------------------------------------------- primality test

# Deterministic for every n < 2**64 (Sinclair / Jaeschke base set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ------------------------------------------------------------- splitting

def _fermat(n, limit=256):
    """Return a factor if n's factors are close together, else None."""
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    for _ in range(limit):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        a += 1
    return None


def _pollard_brent(n):
    """Return a nontrivial factor of composite n (deterministic)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            # Advance r steps (unrolled 4x: the rho loop is the hot path
            # and loop overhead is a measurable share of it).
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = 128 if r - k > 128 else r - k
                for _ in range(step >> 2):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(step & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial; try the next one


# ------------------------------------------------------------ factorise

_CACHE = {}


def factorise(x):
    """Sorted tuple of prime factors of x (empty for x < 2)."""
    cached = _CACHE.get(x)
    if cached is not None:
        return cached
    out = []
    if x >= 2:
        rest = _strip_small(x, out)
        stack = [rest] if rest > 1 else []
        while stack:
            n = stack.pop()
            if n == 1:
                continue
            known = _CACHE.get(n)
            if known is not None:
                out.extend(known)
                continue
            # No factor <= 10000 survived stripping, so a remainder
            # below 10000**2 cannot be composite: skip Miller-Rabin.
            if n < 100_000_000 or _is_prime(n):
                out.append(n)
                continue
            d = _fermat(n)
            if d is None or d <= 1 or d >= n:
                d = _pollard_brent(n)
            stack.append(d)
            stack.append(n // d)
        out.sort()
    result = tuple(out)
    _CACHE[x] = result
    return result


def solve_text(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    if len(nums) >= 2 and nums[0] == len(nums) - 1:
        values = nums[1:]
    elif len(nums) >= 2 and 1 <= nums[0] <= 128 and len(nums) > nums[0]:
        values = nums[1 : 1 + nums[0]]
    else:
        values = nums
    return "\n".join(" ".join(map(str, factorise(v))) for v in values) + "\n"


def main():
    data = sys.stdin.buffer.read()
    if data.split():
        sys.stdout.write(solve_text(data))
        return
    # File-based harness fallback: /input/<name>.in -> /output/<name>.out
    import os

    if os.path.isdir("/input"):
        os.makedirs("/output", exist_ok=True)
        for name in sorted(os.listdir("/input")):
            src = os.path.join("/input", name)
            if not os.path.isfile(src):
                continue
            with open(src, "rb") as fh:
                result = solve_text(fh.read())
            dst_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
            with open(os.path.join("/output", dst_name), "w") as fh:
                fh.write(result)


if __name__ == "__main__":
    main()

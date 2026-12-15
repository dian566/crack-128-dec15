# Crack 128: deterministic Miller-Rabin + Pollard-Brent factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/dian566/crack-128-dec15/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/dian566/crack-128-dec15/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun](https://make.fun) bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
($2 prize pool, free entry, closes 19 Dec 2026 08:00 WIB).

## Problem

Read `N` (1..128), then `N` integers `X` with `2 <= X < 2**62`.
Print `N` lines; each line holds the prime factors of `X` in
non-decreasing order, separated by single spaces. Every hidden case
must finish in under 0.75 s; lowest CPU time wins.

## Solver (`main.py`, pure standard library)

Each number goes through four stages, cheapest first:

1. **Primorial-gcd trial division** — one C-speed `math.gcd` against
   the product of all primes up to 10000 tells whether any small
   factor exists (~10 µs per number); chunk gcds localise it before
   a short extraction loop divides it out with multiplicity.
2. **Short Fermat search** — semiprimes whose factors sit close
   together (and perfect squares) crack almost instantly.
3. **Deterministic Miller-Rabin** for `< 2**64` (Sinclair's base
   set), so primality is proven, never guessed.
4. **Pollard-Brent rho** with batch gcd and a 4x-unrolled inner
   loop for any composite that remains. Seeds are fixed constants,
   so output is byte-identical between runs.

Results are cached, so duplicate inputs are free. If stdin is empty
but an `/input` directory exists, `/input/<name>.in` files are
factored into `/output/<name>.out` instead.

## Run

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## Local benchmarks (this machine, best of 3, incl. interpreter start)

| Case | Time |
|---|---|
| 128 primes near 2^61 | 0.047 s |
| 128 random 62-bit integers | 0.117 s |
| 128 mixed (semiprimes, primes, powers of two, small) | 0.638 s |

Every benchmark output was verified by multiplying the factors back
and checking each factor is prime.

## License

MIT — see [LICENSE](LICENSE).

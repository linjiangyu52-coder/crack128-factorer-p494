# One-Clock Lockstep Brent Factorer

[![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/linjiangyu52-coder/crack128-factorer-p494/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/linjiangyu52-coder/crack128-factorer-p494/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun competition
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` reads the case from `/input/<id>.in` (first line `N`, then `N`
integers below 2^62) and writes each number's prime factors, in
non-decreasing order, to `/output/<id>.out`. With no `/input` directory it
falls back to stdin/stdout, so the public sample pipes straight through.

## How it works

One clock for every number, instead of factoring them one at a time:

1. **Primorial-chunk strip** — primes up to 1000 are packed into products
   under 2^62; one gcd per chunk tests a dozen primes at once and pulls
   out every small factor.
2. **Deterministic Miller-Rabin** — the known 7-base set for `n < 2^64`
   settles primes exactly, no probability involved.
3. **Perfect powers** — squares and odd-exponent powers split instantly
   instead of wasting rho cycles on a repeated factor.
4. **Lockstep Brent rho** — every surviving composite gets its own
   Brent-rho generator (gcd batched 128 differences at a time, seeds
   derived from the number itself), and a round-robin scheduler advances
   them all block by block. A number that splits drops out of the
   rotation; its halves rejoin the next round. No hard semiprime can
   starve the rest of the batch behind it in a queue.

Pure standard library, Python 3.13.

## License

MIT — see [LICENSE](LICENSE).

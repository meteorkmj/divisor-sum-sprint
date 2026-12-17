# Divisor Sum Sprint: Fastest Python

make.fun entry: `main.py` (Python 3.13, stdlib only) reads the sole
`/input/<id>.in` batch (N up to 128, each X up to 2^62-1) and writes
sigma(X), the sum of all positive divisors of each X, one exact
integer per line to `/output/<id>.out`.

Sigma comes from the prime factorisation,
prod((p^(e+1)-1)//(p-1)) over grouped prime powers, in exact
arbitrary-precision arithmetic (answers can pass 2^64). Factoring
pipeline, cheapest first: trial division by the primes up to 100;
deterministic Miller-Rabin for < 2^64 (Sinclair's seven bases, bases
2/7/61 below 2^32) so planted strong pseudoprimes and Carmichael
numbers are judged composite; an exact `math.isqrt` perfect-square
shortcut; batch trial division by every prime in (100, 65536] via
~8192-bit primorial chunks, one C `gcd` per chunk, with split parts
resuming the chunk scan where they were found; and Brent Pollard rho
with gcd batched every 128 steps, fixed start for determinism,
retrying with the next polynomial constant when x^2+1 closes without
a factor. Repeated inputs are cached.

Kit examples pass byte for byte (full 128-number example about 0.27s
locally, inside the 1.4s cap); sigma matches brute force for every
n in 2..4999 and closed forms on constructed semiprimes, prime
squares/powers, pseudoprimes and 2^62-1. See the design notes in
`main.py` for the full rationale and correctness argument.

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/meteorkmj/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/meteorkmj/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/bbulls013/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/bbulls013/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` reads the single file in `/input/<id>.in` (first line `N`, then
`N` integers `X` with `2 <= X <= 2^62 - 1`) and writes the prime factors
of each `X`, non-decreasing with multiplicity, one line per number, to
`/output/<id>.out`. Pure Python 3 standard library, deterministic: two
runs on the same input write identical bytes.

## Approach

The expensive part of factoring in Python is the Python-level loop, so
every stage is arranged to push work into C big-integer operations or to
share one loop iteration between several numbers.

1. **Small factors by primorial gcd.** Factors of two come from a
   trailing-zero count. Then one `gcd(X, P)` per number, where `P` is the
   product of the odd primes up to 2000 (bound scaled down for tiny
   inputs), reveals exactly which small primes divide `X`; each is then
   divided out with its multiplicity. This replaces ~300 Python trial
   divisions per number with a single C gcd. A leftover below `2000^2`
   that is coprime to all those primes is necessarily prime.
2. **Primality.** Larger leftovers are checked for being perfect squares
   (`math.isqrt`) or cubes (floating cube root, verified by cubing), then
   tested with deterministic Miller-Rabin using the seven bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022, which are known to
   decide primality for all integers below 2^64 — comfortably covering
   the 2^62 bound, including the strong pseudoprimes and Carmichael
   numbers that fool small-base tests.
3. **Pollard p-1, packed.** Large composite pieces (at least 50 bits)
   first get a p-1 attempt: `pow(2, lcm(1..1000), M)` where `M` is the
   product of three pieces at once. The exponentiation runs entirely in
   C, and it splits a piece whenever the order of 2 modulo one of its
   prime factors is 1000-smooth, which happens often enough to be far
   cheaper than the rho walk it replaces.
4. **Pollard-Brent with packed moduli.** Remaining composites are split
   by Pollard's rho with Brent's cycle search, batched gcd (product of
   128 differences, reduced modulo the modulus every 8 steps so the
   accumulator stays small), and an unrolled inner loop. Up to eight
   pieces share one walk: the iteration runs modulo the product of the
   pieces (largest grouped with smallest), so a single Python-level step
   advances several rho walks inside C arithmetic. When a batch gcd
   exposes a factor of one piece, that piece is removed and the walk
   continues modulo the product of the rest, keeping its Brent anchor
   and block size. If a batch catches both factors of a piece at once,
   the batch is replayed step by step modulo that piece alone; a walk
   that cycles modulo a whole piece is retried with a different
   polynomial constant and start. Split pieces loop back through the
   square/cube/primality classification until every factor is prime.
   Duplicate inputs are factored once and cached.

## Verification

- All four public examples (`ex1-brief`, `ex2-edges`, `p1-practice`,
  `p2-full`) reproduce the reference output byte for byte.
- Fuzzed against construction-known factorisations and a slow trial
  division reference: hard semiprimes with factors above 2^28 and 2^24,
  primes near 2^62, prime squares/cubes and `p^2 q` products, smooth
  numbers, small-times-large products, uniform random draws, strong
  pseudoprimes to small base sets, Carmichael numbers, duplicates, and
  `N = 1` — over 3,200 numbers, all exact.
- Determinism checked by repeated runs producing identical bytes.

## Benchmarks (local, Python 3.12, wall time including interpreter start)

Public examples, best of 5 runs: `ex1-brief` ~57 ms, `ex2-edges` ~90 ms,
`p1-practice` ~94-98 ms, `p2-full` ~90 ms. A plain Pollard-Brent baseline
(trial division below 1000, same Miller-Rabin bases, Brent with a gcd
every 128 steps, one modulus at a time) took ~58 / ~112 / ~115 / ~117 ms
on the same examples.

On a synthetic hard batch of ~120 numbers (5 semiprimes with both factors
above 2^28, 11 with both above 2^24, plus primes, small-times-large
products, smooth numbers, 3-4 prime products, and prime powers), averaged
over 5 seeds with best-of-2 timing per seed, this entry took ~270 ms per
batch versus ~520 ms for the plain Pollard-Brent baseline — roughly
1.9x faster, and comfortably inside the 0.75 s per-test cap.

Tuning notes from those benchmarks: packing eight rho moduli (largest
with smallest) beat groups of 1-4 and much larger groups; the p-1 stage
at bound 1000 restricted to pieces of at least 50 bits, packed three at
a time, beat bounds 200/500/700/1500/2000 and applying it to every piece;
the primorial bound 2000 was as good as 1000 or 5000 while keeping the
fixed startup cost low; a gcd batch of 128 differences with the product
reduced every 8 steps beat reducing every step by about 20% on hard
semiprimes.

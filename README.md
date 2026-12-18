# Crack128 Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Leo-siri/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Leo-siri/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![License: MIT](https://img.shields.io/github/license/Leo-siri/crack128-factorer?style=flat)](LICENSE)

Fast pure-Python prime factorisation of batches of up to 128 integers
below 2⁶² — an entry for the make.fun bounty
*Crack 128 Big Numbers: Fastest Python Factorer*
(`u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb`).

## Usage

Grader mode: `main.py` reads the single `/input/<id>.in` file (line 1 is
`N`, followed by `N` integers) and writes `/output/<id>.out` with one line
per integer: its prime factors in non-decreasing order, separated by single
spaces.

Local mode: with no `/input/*.in` present it reads stdin and prints:

```console
$ printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
2 2 2 3 3 5
999999937
1000000007 1000000009
```

Standard library only; Python 3.13 in the grader (also runs on 3.10+).
Fully deterministic — repeated runs write identical bytes.

## How it is fast

1. **Small factors in one gcd.** A single `gcd` against the primorial of
   the primes below 1000 (reduced in C) reveals every distinct small prime
   factor at once; multiplicities are then divided out. Smooth numbers
   and small×large products finish almost immediately.
2. **Perfect powers.** Exact square (`isqrt`) and cube (float-seeded,
   exactly verified) tests dispose of prime squares/cubes that Pollard
   rho would need √p steps for.
3. **Exact primality.** Deterministic Miller–Rabin: bases (31, 73) below
   9,080,191; (2, 7, 61) below 4,759,123,141; and the seven bases
   (325, 9375, 28178, 450775, 9780504, 1795265022, 2) below 2⁶⁴. Strong
   pseudoprimes to small prime bases (including
   3825123056546413051, which fools the first eleven prime bases) are
   still split correctly.
4. **Batch Pollard–Brent via CRT.** Composite cores are grouped and
   factored *together* modulo the product of the group. By the Chinese
   remainder theorem, one C-level big-integer mulmod advances the rho
   sequence modulo every prime factor of every core in the group at once.
   A periodic batched `gcd` splits off whichever cores have collided, the
   group modulus shrinks (later steps get cheaper), and the survivors keep
   their progress. Difference products are accumulated for several steps
   between modular reductions, tuned to the modulus size.

## Tests

```console
$ python3 -m unittest discover -s tests -v
```

The suite covers the brief sample (via stdin and via file mode), the
public edge cases (2⁶²−1, the largest prime below 2⁶², 2⁶¹, 3³⁹, prime
squares, strong pseudoprimes, a Carmichael number, a hard semiprime),
prime powers, duplicates, and seeded random batches — including eight
semiprimes with both factors near 2³¹ and a full 128-number batch — with
every factorisation verified independently (sorted, multiplies back,
each factor prime).

## License

MIT — see [LICENSE](LICENSE).

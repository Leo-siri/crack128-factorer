"""Tests for the Crack128 factorer (main.py).

Run with:  python3 -m unittest discover -s tests -v
"""

import os
import random
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import main as factorer


def check_factorisation(case, n, factors):
    """Factors must be sorted, multiply back to n, and each be prime
    (verified here by trial division / a plain independent Miller-Rabin
    to the first twelve prime bases, exact well beyond 2**62)."""
    case.assertEqual(factors, sorted(factors))
    product = 1
    for p in factors:
        product *= p
        case.assertTrue(_independent_is_prime(p), "%d not prime" % p)
    case.assertEqual(product, n)


def _independent_is_prime(n):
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
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class TestBriefSample(unittest.TestCase):
    def test_sample_via_solve_text(self):
        data = b"3\n360\n999999937\n1000000016000000063\n"
        self.assertEqual(
            factorer.solve_text(data),
            "2 2 2 3 3 5\n999999937\n1000000007 1000000009\n",
        )

    def test_sample_via_stdin(self):
        proc = subprocess.run(
            [sys.executable, os.path.join(os.path.dirname(__file__), "..", "main.py")],
            input=b"3\n360\n999999937\n1000000016000000063\n",
            capture_output=True,
            timeout=30,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr.decode())
        self.assertEqual(
            proc.stdout.decode(),
            "2 2 2 3 3 5\n999999937\n1000000007 1000000009\n",
        )


class TestEdges(unittest.TestCase):
    # The public edge cases from the competition brief, with the answers
    # stated or implied there (2**62 - 1, the largest prime below 2**62,
    # 2**61, 3**39, strong pseudoprimes, a Carmichael number, ...).
    CASES = [
        (2, [2]),
        (3, [3]),
        (4, [2, 2]),
        (4611686018427387903, [3, 715827883, 2147483647]),   # 2**62 - 1
        (4611686018427387902, [2, 2305843009213693951]),      # 2**62 - 2
        (4611686018427387847, [4611686018427387847]),         # prime, 2**62-57
        (2305843009213693952, [2] * 61),                      # 2**61
        (4052555153018976267, [3] * 39),                      # 3**39
        (999999874000003969, [999999937, 999999937]),         # prime square
        (2047, [23, 89]),                                     # spsp base 2
        (3215031751, [151, 751, 28351]),                      # spsp 2,3,5,7
        (561, [3, 11, 17]),                                   # Carmichael
        (1001, [7, 11, 13]),
        (4294967297, [641, 6700417]),                         # Fermat F5
        (3336036681641257441, [1278673163, 2608983107]),      # hard semiprime
    ]

    def test_edges(self):
        numbers = [n for n, _ in self.CASES]
        for (n, expected), got in zip(self.CASES, factorer.solve(numbers)):
            self.assertEqual(got, expected, "n=%d" % n)

    def test_strong_pseudoprime_to_first_eleven_prime_bases(self):
        # 3825123056546413051 fools Miller-Rabin to the first eleven prime
        # bases; the deterministic base set used here must still split it.
        n = 3825123056546413051
        factors = factorer.solve([n])[0]
        self.assertGreater(len(factors), 1)
        check_factorisation(self, n, factors)

    def test_duplicates_and_single(self):
        hard = 1000000007 * 1000000009
        self.assertEqual(
            factorer.solve([hard, hard, 97]),
            [[1000000007, 1000000009], [1000000007, 1000000009], [97]],
        )
        self.assertEqual(factorer.solve([2]), [[2]])


class TestConstructedNumbers(unittest.TestCase):
    def test_prime_powers_and_smooth(self):
        numbers = [
            999999937 ** 2,          # square of a prime near 10**9
            1000003 ** 3,            # cube of a prime above 10**6
            2 ** 61,
            3 ** 39,
            2 ** 20 * 3 ** 12 * 5 ** 8 * 7 ** 5,
            999999937 ** 2 * 101,    # p**2 * q shape, small q
            1009 * 1013,             # smallest core product above 1000**2
        ]
        for n, factors in zip(numbers, factorer.solve(numbers)):
            check_factorisation(self, n, factors)

    def test_random_constructed_batches(self):
        rng = random.Random(20261218)

        def random_prime(bits):
            while True:
                cand = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
                if _independent_is_prime(cand):
                    return cand

        batches = []
        # Hard semiprimes: both factors near 2**31.
        batches.append([random_prime(31) * random_prime(31) for _ in range(8)])
        # Mixed shapes like the hidden tests: small x large, triples,
        # primes near the top of the range, smooth numbers.
        mixed = []
        for _ in range(32):
            kind = rng.randrange(5)
            if kind == 0:
                mixed.append(random_prime(rng.randrange(10, 30))
                             * random_prime(rng.randrange(30, 52)))
            elif kind == 1:
                mixed.append(random_prime(20) * random_prime(20)
                             * random_prime(20))
            elif kind == 2:
                mixed.append(random_prime(62))
            elif kind == 3:
                value = 1
                for p in (2, 3, 5, 7, 11, 13):
                    value *= p ** rng.randrange(0, 9)
                mixed.append(max(value, 2))
            else:
                mixed.append(rng.randrange(2, 1 << 62))
        batches.append(mixed)
        # A full-size batch of 128.
        batches.append([rng.randrange(2, 1 << 62) for _ in range(128)])

        for numbers in batches:
            numbers = [n for n in numbers if n < (1 << 62)]
            for n, factors in zip(numbers, factorer.solve(numbers)):
                check_factorisation(self, n, factors)


class TestFileMode(unittest.TestCase):
    def test_process_dirs(self):
        with tempfile.TemporaryDirectory() as tmp:
            in_dir = os.path.join(tmp, "input")
            out_dir = os.path.join(tmp, "output")
            os.makedirs(in_dir)
            with open(os.path.join(in_dir, "case1.in"), "w") as handle:
                handle.write("3\n360\n999999937\n1000000016000000063\n")
            factorer.process_dirs(in_dir, out_dir)
            with open(os.path.join(out_dir, "case1.out")) as handle:
                self.assertEqual(
                    handle.read(),
                    "2 2 2 3 3 5\n999999937\n1000000007 1000000009\n",
                )


if __name__ == "__main__":
    unittest.main()

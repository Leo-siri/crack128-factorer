#!/usr/bin/env python3
"""Crack128: factor up to 128 integers below 2**62, fast, in pure Python.

Input (grader mode):  the single ``/input/<id>.in`` file; line 1 is N,
followed by N integers.  Answers go to ``/output/<id>.out``, one line per
integer, prime factors in non-decreasing order separated by single spaces.
Local mode: if there is no ``/input/*.in`` file, read stdin and print.

Method
------
1.  Small factors: one ``gcd`` against the primorial of the primes below
    1000 (a ~1380-bit integer, reduced in C) reveals every distinct small
    prime factor at once; those primes are then divided out with their
    multiplicities.  Smooth numbers finish here.
2.  Perfect powers: an exact ``isqrt`` square test and a float-seeded,
    exactly verified cube test dispose of prime squares/cubes, which
    Pollard rho would otherwise spend sqrt(p) steps on.
3.  Primality: deterministic Miller-Rabin.  Below 9,080,191 the bases
    (31, 73) decide; below 4,759,123,141 the bases (2, 7, 61) decide;
    below 2**64 the seven bases (325, 9375, 28178, 450775, 9780504,
    1795265022, 2) decide.  Every input is below 2**62, so this is exact
    and immune to the strong pseudoprimes that fool small prime bases.
4.  Splitting composites: Pollard rho with Brent cycle search and batched
    gcd.  The product of differences is accumulated without a modular
    reduction for several steps at a time (the big-integer multiplication
    runs in C), and the advance half of each Brent phase needs only one
    mulmod per step.

    The twist that makes batches of hard numbers cheaper than factoring
    them one by one: several composite "cores" are factored *together*
    modulo N, the product of the cores.  By the Chinese remainder theorem
    the rho sequence modulo N projects onto the rho sequence modulo each
    prime factor of each core, so a single C-level big-integer mulmod
    advances every core in the group at once.  A periodic ``gcd(q, N)``
    reveals whichever cores have collided; those are split off, N shrinks
    (so later steps get cheaper), and the rest keep going with their
    progress intact.  A core whose factors collide in the same batch is
    isolated by replaying that batch modulo the core alone.

Everything is deterministic: fixed starting value and polynomial sequence,
no randomness, so repeated runs write identical bytes.
"""

import os
import sys
from math import gcd, isqrt, prod

# --------------------------------------------------------------------------
# Primes below 1000 and their primorial, built once at import (a bytearray
# sieve; slice assignment does the marking in C).
# --------------------------------------------------------------------------
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:1000:_i] = b"\x00" * len(_sieve[_i * _i:1000:_i])
_SMALL_PRIMES = [i for i in range(1000) if _sieve[i]]
_PRIMORIAL = prod(_SMALL_PRIMES)
del _sieve, _i

# Deterministic Miller-Rabin base sets (see module docstring).
_BASES_BIG = (325, 9375, 28178, 450775, 9780504, 1795265022, 2)
_BASES_MID = (2, 7, 61)        # exact below 4,759,123,141
_BASES_SMALL = (31, 73)        # exact below 9,080,191

# A core with no prime factor <= 1000 and value below 1009**2 must be prime.
_PRIME_FLOOR = 1009 * 1009

# Polynomials x**2 + c tried in order if one ever fails to split a core.
_POLYNOMIALS = (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def _is_prime_core(n):
    """Exact primality for n > 1 with no prime factor <= 1000, n < 2**62."""
    if n < _PRIME_FLOOR:
        return True
    if n < 9080191:
        bases = _BASES_SMALL
    elif n < 4759123141:
        bases = _BASES_MID
    else:
        bases = _BASES_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1   # exponent of 2 in n - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _strip_small(n, out):
    """Divide every prime factor <= 1000 out of n, appending them to out.

    Returns the remaining cofactor (1, prime, or a composite whose prime
    factors all exceed 1000).
    """
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # g is the product of the *distinct* small primes dividing n.
        # Factoring g by trial division is cheap: the scan stops at
        # sqrt(g), so a lone prime near 1000 is recognised immediately.
        t = g
        for p in _SMALL_PRIMES:
            if p * p > t:
                break
            if t % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                t //= p
                if t == 1:
                    break
        if t > 1:   # the last distinct small prime factor
            while n % t == 0:
                out.append(t)
                n //= t
    return n


def _classify(v, out, queue):
    """Dispose of a core v > 1 with no prime factor <= 1000.

    Primes and perfect powers are resolved into ``out``; a genuine
    composite is appended to ``queue`` as ``[v, out]`` for rho splitting.
    """
    if v < _PRIME_FLOOR:
        out.append(v)
        return
    r = isqrt(v)
    if r * r == v:
        sub = _factor_value(r)
        out.extend(sub)
        out.extend(sub)
        return
    # Cube test: float seed (v < 2**62, root < 2**21), exact verification.
    cr = round(v ** (1.0 / 3.0))
    for cand in (cr - 2, cr - 1, cr, cr + 1, cr + 2):
        if cand > 1 and cand * cand * cand == v:
            sub = _factor_value(cand)
            out.extend(sub)
            out.extend(sub)
            out.extend(sub)
            return
    if _is_prime_core(v):
        out.append(v)
    else:
        queue.append([v, out])


def _factor_value(v):
    """Full sorted factor list of a single integer v >= 1 (no batching)."""
    out = []
    if v > 1:
        v = _strip_small(v, out)
        if v > 1:
            queue = []
            _classify(v, out, queue)
            while queue:
                core, sink = queue.pop()
                g = _pollard(core)
                _classify(g, sink, queue)
                _classify(core // g, sink, queue)
    out.sort()
    return out


def _pollard(n):
    """Return a nontrivial factor of composite n via Brent's rho.

    Batched gcd every 32 steps; the difference product is reduced modulo n
    only every 8 steps, which is measurably cheaper than a mulmod per step.
    """
    for c in _POLYNOMIALS:
        y = 2
        q = 1
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            # Advance phase: r steps of f alone (one mulmod per step).
            rr = r
            while rr >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rr -= 8
            while rr:
                y = (y * y + c) % n
                rr -= 1
            # Window phase: r steps accumulating q *= (x - y).
            k = 0
            while k < r and g == 1:
                ys = y
                m = r - k
                if m > 32:
                    m = 32
                mm = m
                while mm >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    mm -= 8
                while mm:
                    y = (y * y + c) % n
                    q *= x - y
                    mm -= 1
                q %= n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 19:
                break   # pathological polynomial for this n; try the next
        if g == n:
            # Both factors entered q in the last batch: replay it step by
            # step to isolate the first one.
            g = 1
            yy = ys
            while g == 1:
                yy = (yy * yy + c) % n
                g = gcd(x - yy, n)
            if g == n:
                continue
        if 1 < g < n:
            return g
    raise ArithmeticError("Pollard rho failed to split %d" % n)


def _split_core(item, g, queue):
    """Split core item=[v, out] by its nontrivial factor g.

    The factor g is classified (prime factors to out, a composite part to
    ``queue``).  Returns the cofactor if it is still composite and should
    stay in the batch, or None if the core is fully resolved.
    """
    v, out = item
    cofactor = v // g
    _classify(g, out, queue)
    pending = []
    _classify(cofactor, out, pending)
    if pending:
        return cofactor
    return None


def _batch_group(items, queue):
    """Factor a group of composite cores together modulo their product.

    ``items`` is a list of [core, out].  Every core is split at least once
    (or resolved); newly exposed composite parts go to ``queue``.  Returns
    a list of cores that could not be split this way and need individual
    Pollard rho (only after a pathological step cap).
    """
    cores = [item[:] for item in items]
    modulus = 1
    for v, _out in cores:
        modulus *= v
    c = 1
    y = 2 % modulus
    q = 1
    r = 1
    fallback = []
    while modulus > 1 and cores:
        x = y
        # Advance phase.
        rr = r
        while rr >= 8:
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            rr -= 8
        while rr:
            y = (y * y + c) % modulus
            rr -= 1
        # Window phase, gcd check every 32 steps.
        k = 0
        while k < r and modulus > 1 and cores:
            ys = y
            xs = x
            m = r - k
            if m > 32:
                m = 32
            # How many difference factors to accumulate before reducing q
            # modulo the (possibly large) group modulus: keep q below
            # roughly 500 bits so the C multiplication stays cheap.
            bits = modulus.bit_length()
            mm = m
            if bits > 170:
                while mm:
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
                    mm -= 1
            elif bits > 90:
                while mm >= 2:
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    q %= modulus
                    mm -= 2
                while mm:
                    y = (y * y + c) % modulus
                    q *= x - y
                    mm -= 1
            else:
                while mm >= 4:
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    y = (y * y + c) % modulus
                    q *= x - y
                    q %= modulus
                    mm -= 4
                while mm:
                    y = (y * y + c) % modulus
                    q *= x - y
                    mm -= 1
            q %= modulus
            hit = gcd(q, modulus)
            if hit > 1:
                survivors = []
                for item in cores:
                    v, out = item
                    gv = gcd(hit, v)
                    if gv == 1:
                        survivors.append(item)
                        continue
                    if gv == v:
                        # Every prime factor of v entered q in this batch.
                        # Replay the batch modulo v to isolate one factor;
                        # neither factor divided q at the previous check,
                        # so the first collision is inside this window.
                        yy = ys % v
                        xx = xs % v
                        found = 1
                        for _ in range(m):
                            yy = (yy * yy + c) % v
                            gg = gcd(xx - yy, v)
                            if gg > 1:
                                found = gg
                                break
                        if 1 < found < v:
                            gv = found
                        else:
                            fallback.append(item)
                            modulus //= v
                            continue
                    remaining = _split_core(item, gv, queue)
                    if remaining is None:
                        modulus //= v
                    else:
                        modulus //= gv
                        survivors.append([remaining, out])
                cores = survivors
                if modulus > 1:
                    # Project the rho state onto the surviving moduli.
                    # Divisibility of q by surviving prime factors is
                    # preserved exactly by this reduction.
                    x %= modulus
                    y %= modulus
                    q %= modulus
                    if q == 0:
                        q = 1
            k += m
        r <<= 1
        if r > 1 << 19:
            fallback.extend(cores)
            break
    return fallback


def solve(numbers):
    """Factor every integer in ``numbers``; return a list of sorted lists."""
    # Factor each distinct value once; duplicates reuse the answer.
    unique = list(dict.fromkeys(numbers))
    results = {n: [] for n in unique}
    queue = []
    for n in unique:
        if n > 1:
            core = _strip_small(n, results[n])
            if core > 1:
                _classify(core, results[n], queue)
    while queue:
        if len(queue) == 1:
            core, out = queue.pop()
            g = _pollard(core)
            _classify(g, out, queue)
            _classify(core // g, out, queue)
            continue
        # Group the largest cores together, capping the group modulus at
        # about 512 bits so each shared mulmod stays in the cheap range
        # of Python's big-integer multiplication.
        queue.sort(key=lambda item: item[0].bit_length(), reverse=True)
        group = []
        total_bits = 0
        for item in queue:
            bits = item[0].bit_length()
            if group and (len(group) >= 8 or total_bits + bits > 512):
                break
            group.append(item)
            total_bits += bits
        del queue[:len(group)]
        for core, out in _batch_group(group, queue):
            g = _pollard(core)
            _classify(g, out, queue)
            _classify(core // g, out, queue)
    answers = []
    for n in numbers:
        factors = results[n]
        factors.sort()
        answers.append(factors)
    return answers


def solve_text(data):
    """Parse the brief's input format from bytes; return the output text."""
    values = list(map(int, data.split()))
    if not values:
        return ""
    count = values[0]
    numbers = values[1:1 + count]
    lines = [" ".join(map(str, factors)) for factors in solve(numbers)]
    return "\n".join(lines) + "\n"


def process_dirs(input_dir, output_dir):
    """Grader mode: answer every ``<id>.in`` in input_dir into output_dir."""
    os.makedirs(output_dir, exist_ok=True)
    for name in sorted(os.listdir(input_dir)):
        if name.endswith(".in"):
            with open(os.path.join(input_dir, name), "rb") as handle:
                answer = solve_text(handle.read())
            out_name = name[:-3] + ".out"
            with open(os.path.join(output_dir, out_name), "w") as handle:
                handle.write(answer)


def main():
    if os.path.isdir("/input") and any(
            name.endswith(".in") for name in os.listdir("/input")):
        process_dirs("/input", "/output")
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_text(data))


if __name__ == "__main__":
    main()

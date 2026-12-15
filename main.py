"""Fast prime factorisation of up to 128 integers below 2**62.

Strategy (pure Python, standard library only):

1.  Strip factors of two with a trailing-zero count, then strip every
    odd prime factor up to a bound B in one shot: a single gcd against
    the primorial (product of the odd primes <= B) reveals exactly which
    small primes divide a number.  This replaces hundreds of Python-level
    trial divisions per number with one C-level gcd.
2.  A leftover below B*B that is coprime to all primes <= B must be prime.
    Larger leftovers get a deterministic Miller-Rabin test: the seven
    bases 2, 325, 9375, 28178, 450775, 9780504, 1795265022 are known to
    decide primality for every integer below 2**64, so they certainly
    cover the range below 2**62.  Perfect squares and cubes are split
    first with isqrt / a floating cube root verified by cubing.
3.  Large composite pieces first get a Pollard p-1 attempt: pow(2, E, n)
    with E = lcm(1..1000) is evaluated entirely in C, and it splits a
    piece whenever the order of 2 modulo one of its prime factors is
    1000-smooth -- surprisingly often, and far cheaper than the rho walk
    it can replace.  Candidates are packed three moduli at a time into
    a single pow.
4.  Remaining composites are split with Pollard's rho using Brent's
    cycle search, batched gcd (the product of 128 differences at a time,
    reduced modulo n every 8 steps), an unrolled inner loop, and --
    the main trick -- several moduli packed into one: the walk runs
    modulo the product of up to eight pieces at once (the largest piece
    grouped with the smallest ones), so one Python-level iteration
    advances several rho walks simultaneously inside C big-integer
    arithmetic.  When a gcd exposes a factor of one piece, that piece is
    removed and the walk continues modulo the product of the rest with
    its Brent anchor and block size intact.

Everything is deterministic: fixed polynomial, fixed start, fixed bases.
"""

import os
from math import gcd, isqrt, prod


def primes_upto(bound):
    """All primes <= bound, via an odd-only bytearray sieve."""
    if bound < 2:
        return []
    half = (bound + 1) // 2
    sieve = bytearray(b"\x01") * half
    sieve[0] = 0
    root = isqrt(bound)
    step = 3
    while step <= root:
        if sieve[step // 2]:
            start = step * step // 2
            sieve[start::step] = b"\x00" * ((half - 1 - start) // step + 1)
        step += 2
    primes = [2]
    pos = sieve.find(1, 1)
    while pos != -1:
        primes.append(2 * pos + 1)
        pos = sieve.find(1, pos + 1)
    return primes


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (n odd, n > 2)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# (constant, start) pairs for the rho polynomial y -> y*y + c.  The first
# is used normally; the rest are fallbacks if a walk ever cycles modulo a
# whole piece without splitting it.
_RHO_TRIES = ((1, 2), (7, 3), (11, 5), (13, 7), (17, 11))


def rho_split_group(pieces, try_index=0):
    """Split each composite in `pieces` (distinct values).

    Returns a dict mapping each piece to a proper factor of it.  The walk
    runs modulo the product of all pieces still unsplit.
    """
    c, y = _RHO_TRIES[try_index % len(_RHO_TRIES)]
    y += try_index  # later retries also shift the start, just in case
    remaining = list(pieces)
    result = {}
    modulus = prod(remaining)
    y %= modulus
    block = 1
    while remaining:
        anchor = y
        # Advance the walk by `block` steps.
        rem = block
        while rem >= 8:
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            rem -= 8
        for _ in range(rem):
            y = (y * y + c) % modulus
        done = 0
        while done < block and remaining:
            batch_start = y
            steps = 128 if block - done > 128 else block - done
            q = 1
            left = steps
            while left >= 8:
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                y = (y * y + c) % modulus
                q *= anchor - y
                q %= modulus
                left -= 8
            for _ in range(left):
                y = (y * y + c) % modulus
                q *= anchor - y
            done += steps
            g = gcd(q, modulus)
            if g == 1:
                continue
            solved = []
            for n in remaining:
                gn = gcd(g, n)
                if gn == 1:
                    continue
                if gn < n:
                    result[n] = gn
                    solved.append(n)
                    continue
                # The batch caught both factors at once: replay it step
                # by step modulo this piece alone to isolate one factor.
                yy = batch_start % n
                xx = anchor % n
                found = 0
                for _ in range(steps):
                    yy = (yy * yy + c) % n
                    gg = gcd(xx - yy, n)
                    if 1 < gg < n:
                        found = gg
                        break
                    if gg == n:
                        break
                if found:
                    result[n] = found
                else:
                    # Walk cycled modulo the whole piece; retry it alone
                    # with a different polynomial.
                    result[n] = rho_split_group([n], try_index + 1)[n]
                solved.append(n)
            if solved:
                for n in solved:
                    remaining.remove(n)
                if remaining:
                    modulus = prod(remaining)
                    anchor %= modulus
                    y %= modulus
        block *= 2
        if block > 1 << 19 and remaining:
            # Far beyond the expected walk length for factors below
            # 2**31; restart the survivors with a fresh polynomial.
            for n in remaining:
                result[n] = rho_split_group([n], try_index + 1)[n]
            break
    return result


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        tokens = fh.read().split()
    numbers = list(map(int, tokens[1:]))

    # Deduplicate, remembering first-seen order.
    unique = {}
    for x in numbers:
        if x not in unique:
            unique[x] = len(unique)
    factors = [[] for _ in range(len(unique))]

    count = len(numbers)
    bound = 2000 if count >= 32 else 1000 if count >= 8 else 200
    primes = primes_upto(max(bound, 1000))
    odd_primes = [p for p in primes if p != 2 and p <= bound]
    primorial = prod(odd_primes)

    # Pollard p-1 exponent: lcm(1..1000), built from prime powers.
    pminus1_exp = 1
    for p in primes:
        if p > 1000:
            break
        power = p
        while power * p <= 1000:
            power *= p
        pminus1_exp *= power

    # Distinct prime factors of small gcd values, cached.
    small_factor_cache = {}

    def distinct_small_factors(g):
        cached = small_factor_cache.get(g)
        if cached is not None:
            return cached
        rest = g
        found = []
        for p in odd_primes:
            if p * p > rest:
                break
            if rest % p == 0:
                found.append(p)
                while rest % p == 0:
                    rest //= p
                if rest == 1:
                    break
        if rest > 1:
            found.append(rest)
        result = tuple(found)
        small_factor_cache[g] = result
        return result

    # Strip small factors; collect the leftover piece of each number.
    pieces = {}  # value -> list of owner indices (may repeat an owner)
    for x, owner in unique.items():
        out = factors[owner]
        twos = (x & -x).bit_length() - 1
        if twos:
            out.extend([2] * twos)
            x >>= twos
        if x > 1:
            g = gcd(x, primorial)
            if g > 1:
                for p in distinct_small_factors(g):
                    while x % p == 0:
                        out.append(p)
                        x //= p
        if x > 1:
            pieces.setdefault(x, []).append(owner)

    bound_sq = bound * bound
    while pieces:
        composites = []
        next_pieces = {}

        def push(value, owners):
            if value > 1:
                next_pieces.setdefault(value, []).extend(owners)

        for value, owners in pieces.items():
            if value < bound_sq:
                for owner in owners:
                    factors[owner].append(value)
                continue
            root = isqrt(value)
            if root * root == value:
                push(root, owners)
                push(root, owners)
                continue
            approx = round(value ** (1.0 / 3.0))
            cube_root = 0
            for cand in (approx - 1, approx, approx + 1):
                if cand > 1 and cand * cand * cand == value:
                    cube_root = cand
                    break
            if cube_root:
                push(cube_root, owners)
                push(cube_root, owners)
                push(cube_root, owners)
                continue
            if is_prime(value):
                for owner in owners:
                    factors[owner].append(value)
            else:
                composites.append(value)

        if composites:
            splits = {}
            # Pollard p-1 on the large pieces, three moduli packed into
            # one C-level pow.  Small pieces are cheap for rho anyway.
            candidates = [n for n in composites if n.bit_length() >= 50]
            candidates.sort(key=int.bit_length, reverse=True)
            for i in range(0, len(candidates), 3):
                group = candidates[i:i + 3]
                modulus = prod(group)
                g = gcd(pow(2, pminus1_exp, modulus) - 1, modulus)
                if g > 1:
                    for n in group:
                        gn = gcd(g, n)
                        if 1 < gn < n:
                            splits[n] = gn
            rest = [n for n in composites if n not in splits]
            # Group pieces for packed walks: largest with smallest, so a
            # hard piece spends most of its walk at single-modulus cost
            # once its easy companions split off.
            rest.sort(key=int.bit_length)
            lo = 0
            hi = len(rest) - 1
            while lo <= hi:
                group = [rest[hi]]
                hi -= 1
                while len(group) < 8 and lo <= hi:
                    group.append(rest[lo])
                    lo += 1
                splits.update(rho_split_group(group))
            for n, d in splits.items():
                owners = pieces[n]
                push(d, owners)
                push(n // d, owners)
        pieces = next_pieces

    lines = []
    for x in numbers:
        lines.append(" ".join(map(str, sorted(factors[unique[x]]))))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()

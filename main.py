"""Fastest-Python factorizer for batches of up to 128 integers below 2^62.

Reads the single file in /input and writes prime factors, with multiplicity
and in non-decreasing order, to the matching file in /output.

Method, in the order each number meets it:

1. Small factors are stripped with one gcd against the primorial of the
   primes below 1000 (a single C-level gcd instead of 168 trial divisions).
   Only the primes actually dividing that gcd are then divided out.
2. Primality is decided by deterministic Miller-Rabin.  Below the published
   strong-pseudoprime thresholds the first few prime bases suffice; above
   them the seven bases [2, 325, 9375, 28178, 450775, 9780504, 1795265022]
   decide every integer below 2^64.  Bases are ordered so that a strong
   pseudoprime to a small set of bases meets a base it fails early.
3. A short Fermat search (which also catches exact squares) and an exact
   cube check split close-prime products and prime powers instantly.
4. Remaining composites are split with Pollard's rho in Brent's form,
   batched gcds, and one twist: several numbers are run at once modulo
   the lcm of their values.  The packed sequence projects onto each
   number's own rho sequence, so a gcd against the packed modulus reveals
   a factor of whichever component collided, while the arithmetic is done
   by a few wide C-level multiplications instead of many Python-level
   ones.  Finished components are removed from the modulus at once.
   Because the hardest few numbers dominate the running time, the pool is
   screened in stages of doubling block size and the survivors are
   regrouped (their sequence values recombined by CRT) so that hard
   numbers keep sharing packed arithmetic instead of finishing alone.
5. Between the early screening stages and the long rho stages, the
   survivors get one packed Pollard p-1 pass: 2 raised to lcm(1..1000),
   then to lcm(1..3000), modulo the lcm of each group of four, with a
   gcd after each exponent.  For a prime factor near 2^31, p-1 is
   3000-smooth often enough that this C-level powmod work (a few wide
   exponentiations instead of thousands of Python-level rho steps)
   removes a useful share of the hardest numbers before rho resumes.
   Numbers it cannot split, including any where both factors divide
   the gcd at once, simply continue into the rho stages unchanged.

Everything is deterministic: fixed polynomial, fixed start, fixed order.
"""

import os
from math import gcd, isqrt

# Primes below 3000 by sieve (cheaper at startup than a literal table).
# Those below 1000 give the primorial for one-gcd small-factor stripping;
# all of them give the p-1 exponents below.
_sieve = bytearray(b"\x01") * 3000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 55):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = bytes(len(_sieve[_i * _i :: _i]))
_ALL_PRIMES = [i for i in range(2, 3000) if _sieve[i]]
PRIMES = [p for p in _ALL_PRIMES if p < 1000]
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p


def _lcm_exponent(bound):
    """lcm(1..bound): the product of the prime powers p^e <= bound."""
    exponent = 1
    for p in _ALL_PRIMES:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        exponent *= q
    return exponent


# Pollard p-1 stage exponents: first lcm(1..1000), then the multiplier
# that extends it to lcm(1..3000), so the second powmod only pays for
# the extra smoothness bound.
_PM1_FIRST = _lcm_exponent(1000)
PM1_EXPONENTS = (_PM1_FIRST, _lcm_exponent(3000) // _PM1_FIRST)

# Quadratic residues mod 64, to skip most square-root tests in Fermat search.
SQUARES64 = {(i * i) & 63 for i in range(64)}

# Brent block-size caps for the rho screening stages before and after the
# p-1 pass; 0 means "run to the end".  Regrouping between caps keeps the
# surviving hard numbers packed together.
PRE_STAGES = (128, 512)
POST_STAGES = (2048, 8192, 0)


def is_prime(n):
    """Deterministic primality for n coprime to PRIMORIAL (see module doc)."""
    if n < 1000000:
        # A composite here would have a prime factor below 1000.
        return n > 1
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 3215031751:
        bases = (2, 7, 5, 3)
    elif n < 3474749660383:
        bases = (2, 13, 11, 7, 5, 3)
    elif n < 341550071728321:
        bases = (2, 17, 13, 11, 7, 5, 3)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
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


def fermat_factor(n):
    """Exact square root, or a factor from a few Fermat steps, else None.

    Catches products of two close primes (which Pollard's rho finds only
    after ~sqrt(p) steps) at a cost of a few modular checks per composite.
    """
    a = isqrt(n)
    if a * a == n:
        return a
    if n < 1 << 36:
        return None
    a += 1
    b2 = a * a - n
    for _ in range(24):
        if b2 & 63 in SQUARES64:
            b = isqrt(b2)
            if b * b == b2 and a > b + 1:
                return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def cube_factor(n):
    """Cube root of n if n is an exact cube, else None."""
    r = round(n ** (1 / 3))
    for cand in (r, r - 1, r + 1):
        if cand > 1 and cand * cand * cand == n:
            return cand
    return None


def pollard_single(n, c=1):
    """One Brent rho split of composite n; restarts with a new polynomial
    in the rare case a whole batch collides modulo both prime factors."""
    y = 2
    r = 1
    while True:
        x = y
        g = 1
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            m = r - k
            if m > 128:
                m = 128
            q = 1
            for _ in range(m):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += m
        if g == 1:
            r <<= 1
            continue
        if g < n:
            return g
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g < n:
            return g
        c += 1
        y = 2
        r = 1


def group_sizes(n):
    """Split n pool items into packed groups, mostly of four.

    Four 62-bit moduli pack to ~248 bits, where one wide multiplication
    is far cheaper than four narrow ones; five is nearly as good, three
    still worthwhile, so remainders are folded into 3s and 5s.
    """
    if n <= 5:
        return [n]
    sizes = []
    while n > 0:
        if n == 6:
            sizes += [3, 3]
            break
        if n == 7:
            sizes += [4, 3]
            break
        if n == 9:
            sizes += [5, 4]
            break
        if n == 10:
            sizes += [5, 5]
            break
        sizes.append(4)
        n -= 4
    return sizes


def run_group(items, cap, done):
    """Run packed Brent rho on items ([n, dest, y, r] lists) for blocks
    with r <= cap (cap 0 = no limit).  Finished items are appended to
    done as (item, factor); survivors return with y and r updated, ready
    to be regrouped.  All items share the same block schedule, so their
    sequence values are mutually consistent modulo any common factor and
    CRT recombination below is always solvable."""
    # Recombine the per-item sequence values modulo lcm of the items.
    y = items[0][2]
    mod = items[0][0]
    for it in items[1:]:
        ni = it[0]
        g = gcd(mod, ni)
        t = (((it[2] - y) // g) * pow(mod // g, -1, ni // g)) % (ni // g)
        y += mod * t
        mod = mod // g * ni
    c = 1
    r = items[0][3]
    active = list(items)
    while active and (cap == 0 or r <= cap):
        x = y
        # Advance the sequence r steps (the Brent "teleport" phase).
        if r >= 8:
            for _ in range(r >> 3):
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
                y = (y * y + c) % mod
            for _ in range(r & 7):
                y = (y * y + c) % mod
        else:
            for _ in range(r):
                y = (y * y + c) % mod
        # Scan r steps, batching the differences into one gcd per batch.
        k = 0
        while k < r and active:
            ys = y
            batch = 32 if r < 512 else 128
            m = r - k
            if m > batch:
                m = batch
            q = 1
            if m >= 4:
                for _ in range(m >> 2):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                for _ in range(m & 3):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
            else:
                for _ in range(m):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
            k += m
            g = gcd(q, mod)
            if g == 1:
                continue
            remaining = []
            backtrack = []
            for it in active:
                n = it[0]
                gi = gcd(n, g)
                if gi == 1:
                    remaining.append(it)
                elif gi < n:
                    done.append((it, gi))
                else:
                    backtrack.append(it)
            if backtrack:
                # The batch collided modulo every prime factor of these
                # items; replay it step by step to isolate one factor.
                yy = ys
                pending = backtrack
                for _ in range(m):
                    yy = (yy * yy + c) % mod
                    gg = gcd(x - yy, mod)
                    if gg == 1:
                        continue
                    still = []
                    for it in pending:
                        n = it[0]
                        gi = gcd(n, gg)
                        if 1 < gi < n:
                            done.append((it, gi))
                        elif gi == n:
                            # Full collision at one step: split this
                            # item on its own with another polynomial.
                            done.append((it, pollard_single(n, c=2)))
                        else:
                            still.append(it)
                    pending = still
                    if not pending:
                        break
                remaining += pending
            active = remaining
            if active:
                # Drop finished components from the packed modulus.
                mod = 1
                for it in active:
                    mod = mod // gcd(mod, it[0]) * it[0]
                y %= mod
                x %= mod
        r <<= 1
    for it in active:
        it[2] = y % it[0]
        it[3] = r
    return active


def rho_stages(remaining, caps, stack):
    """Run packed Brent rho through the given block-size caps, pushing
    the two halves of each split onto stack.  Survivors are regrouped
    between caps so the hardest numbers stay packed together."""
    for cap in caps:
        if not remaining:
            break
        done = []
        nxt = []
        i = 0
        for size in group_sizes(len(remaining)):
            nxt += run_group(remaining[i:i + size], cap, done)
            i += size
        for it, d in done:
            stack.append((d, it[1], True))
            stack.append((it[0] // d, it[1], True))
        remaining = nxt
    return remaining


def pm1_stage(items, stack):
    """One packed Pollard p-1 pass over the rho-screening survivors.

    Groups of four share a modulus (their lcm), so each exponentiation
    is a single wide C-level powmod; a gcd after each exponent reveals
    every component whose prime factor p has p-1 dividing the exponent.
    Split halves go onto stack; everything else, including a number
    whose whole value divides the gcd (both factors hit at once), is
    returned untouched for the remaining rho stages."""
    survivors = []
    for i in range(0, len(items), 4):
        active = items[i:i + 4]
        mod = 1
        for it in active:
            mod = mod // gcd(mod, it[0]) * it[0]
        a = 2
        for exponent in PM1_EXPONENTS:
            if not active:
                break
            a = pow(a, exponent, mod)
            g = gcd(a - 1, mod)
            if g == 1:
                continue
            nxt = []
            for it in active:
                gi = gcd(it[0], g)
                if gi == 1:
                    nxt.append(it)
                elif gi < it[0]:
                    stack.append((gi, it[1], True))
                    stack.append((it[0] // gi, it[1], True))
                else:
                    survivors.append(it)
            active = nxt
            if active:
                # Drop finished components from the packed modulus.
                mod = 1
                for it in active:
                    mod = mod // gcd(mod, it[0]) * it[0]
                a %= mod
        survivors += active
    return survivors


def solve_pool(pool, stack):
    """Split every composite in pool, pushing the two halves of each split
    onto stack for classification: early rho screening, one packed p-1
    pass over the survivors, then the long rho stages."""
    pool.sort(key=lambda t: -t[0].bit_length())
    remaining = rho_stages(pool, PRE_STAGES, stack)
    if remaining:
        remaining = pm1_stage(remaining, stack)
    rho_stages(remaining, POST_STAGES, stack)


def factor_all(nums):
    """Return the answer line for each input number, in input order."""
    cache = {}
    dests = []
    stack = []
    for x in nums:
        dest = cache.get(x)
        if dest is None:
            dest = []
            cache[x] = dest
            stack.append((x, dest, False))
        dests.append(dest)
    while stack:
        pool = []
        current, stack = stack, []
        for m, dest, stripped in current:
            if m == 1:
                continue
            if not stripped:
                g = gcd(m, PRIMORIAL)
                if g > 1:
                    # Divide out only the primes that divide g; once the
                    # leftover kernel is 1 or prime, stop scanning.
                    kernel = g
                    for p in PRIMES:
                        if p * p > kernel:
                            break
                        if kernel % p == 0:
                            while m % p == 0:
                                dest.append(p)
                                m //= p
                            kernel //= p
                            if kernel == 1:
                                break
                    if kernel > 1:
                        while m % kernel == 0:
                            dest.append(kernel)
                            m //= kernel
                    if m == 1:
                        continue
            if is_prime(m):
                dest.append(m)
                continue
            f = fermat_factor(m)
            if f is not None:
                stack.append((f, dest, True))
                stack.append((m // f, dest, True))
                continue
            cf = cube_factor(m)
            if cf is not None:
                stack.append((cf, dest, True))
                stack.append((cf * cf, dest, True))
                continue
            pool.append([m, dest, 2, 1])
        if pool:
            solve_pool(pool, stack)
    lines = []
    seen = {}
    for x, dest in zip(nums, dests):
        line = seen.get(x)
        if line is None:
            dest.sort()
            line = " ".join(map(str, dest))
            seen[x] = line
        lines.append(line)
    return lines


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    nums = list(map(int, data[1:1 + int(data[0])]))
    out = "\n".join(factor_all(nums)) + "\n"
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as fh:
        fh.write(out)


if __name__ == "__main__":
    main()

"""Factor up to 128 integers below 2**62, fast.

One clock for every number: after a primorial-chunk strip and a
deterministic Miller-Rabin pass, every surviving composite gets its own
Brent-rho generator, and a round-robin scheduler advances them all in
lockstep blocks.  A number that splits drops out of the rotation; its
halves rejoin the next round.  Nothing waits on one hard semiprime while
the rest sit idle in a queue behind it.
"""

import os
import sys
from math import gcd, isqrt


def _primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


# Primorial chunks: products of consecutive primes <= 1000, each product
# kept under 2**62 so a single gcd per chunk tests ~a dozen primes.
CHUNKS = []
_acc, _cur = 1, []
for _p in _primes(1000):
    if _acc * _p >= (1 << 62):
        CHUNKS.append((_acc, _cur))
        _acc, _cur = 1, []
    _acc *= _p
    _cur.append(_p)
if _cur:
    CHUNKS.append((_acc, _cur))

# Deterministic Miller-Rabin bases for n < 2**64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in MR_BASES:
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


def perfect_power(n):
    """Return (base, exp) if n is a perfect power with exp >= 2, else None."""
    root = isqrt(n)
    if root * root == n:
        return root, 2
    # Odd exponents only; even ones were caught by the square test.
    for exp in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61):
        if (1 << exp) > n:
            break
        base = round(n ** (1.0 / exp))
        for cand in (base - 1, base, base + 1):
            if cand > 1 and pow(cand, exp) == n:
                return cand, exp
    return None


def brent_steps(n):
    """Generator: yields None per block of work, returns a factor of n.

    Brent's rho with gcd batching (128 differences per gcd).  Seeds are
    derived from n, so every run walks the same polynomials.
    """
    seed = (n ^ (n >> 33)) & 0xFFFFFFFF
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        y = seed % n
        c = (seed >> 17) % (n - 1) + 1
        g = 1
        r = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += lim
                yield None
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Unlucky polynomial (g == n even after backtracking): reseed.


def strip_small(n, out):
    """Pull every prime factor <= 1000 out of n into out; return the rest."""
    for prod, primes in CHUNKS:
        if n == 1:
            break
        if gcd(n, prod) == 1:
            continue
        for p in primes:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    return n


def factor_all(values):
    """Return a list of sorted prime-factor lists, one per input value."""
    results = [[] for _ in values]
    # Work items: (index, composite still to split).
    pending = []
    for i, v in enumerate(values):
        rest = strip_small(v, results[i])
        if rest > 1:
            pending.append((i, rest))
    while pending:
        # Classify: primes and perfect powers settle immediately,
        # the rest enter the lockstep rotation together.
        rotation = []
        nxt = []
        for i, n in pending:
            if is_prime(n):
                results[i].append(n)
                continue
            pp = perfect_power(n)
            if pp is not None:
                base, exp = pp
                nxt.extend([(i, base)] * exp)
                continue
            rotation.append((i, n, brent_steps(n)))
        # Round-robin: one block per generator per pass, until every
        # composite in this round has split.
        while rotation:
            still = []
            for i, n, gen in rotation:
                try:
                    next(gen)
                    still.append((i, n, gen))
                except StopIteration as done:
                    d = done.value
                    nxt.append((i, d))
                    nxt.append((i, n // d))
            rotation = still
        pending = nxt
    for facs in results:
        facs.sort()
    return results


def solve_text(text):
    nums = [int(t) for t in text.split()]
    if not nums:
        return ""
    values = nums[1 : 1 + nums[0]]
    return "".join(
        " ".join(map(str, facs)) + "\n" for facs in factor_all(values)
    )


def main():
    if os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
        if names:
            os.makedirs("/output", exist_ok=True)
            for name in names:
                with open(os.path.join("/input", name)) as fh:
                    result = solve_text(fh.read())
                with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                    fh.write(result)
            return
    sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()

"""Sum of divisors sigma(X) for up to 128 integers X in [2, 2^62 - 1].

Strategy, tuned for the 1.4 s per-test cap and the least-CPU ranking:

1. Strip every prime factor below 1000 with ONE gcd against the product of
   those primes (a squarefree primorial-style batch).  A gcd of 1 proves
   there is nothing to strip, which is the common case for primes and for
   products of two large primes; only when the gcd exceeds 1 do we walk the
   prime list, and we stop as soon as the gcd is used up.
2. A leftover below 1009**2 is prime outright (its factors would all be at
   least 1009).  Perfect squares and cubes are split by exact integer
   roots before any primality test, so prime squares, prime cubes and
   squares of semiprimes never reach Pollard rho.  The cube root starts
   from a floating-point estimate but is adjusted and verified with exact
   integer arithmetic, so a product of close primes is never taken for a
   perfect power.
3. Primality is decided exactly for every 64-bit integer: bases (2, 7, 61)
   below 2**32, and the seven bases (2, 325, 9375, 28178, 450775, 9780504,
   1795265022) at and above it.  Both sets are proven deterministic for
   their ranges, so strong pseudoprimes and Carmichael numbers are still
   recognised as composite.  Base 2 runs first, so most composites are
   rejected by a single modular exponentiation.
4. Composites are split with Pollard's rho in Brent's form, batching the
   gcd every 256 steps (measured against 32/64/128/512: 256 was fastest,
   and reducing the batch product modulo n at every step beat deferring
   the reduction, whose growing multiplications cost more than the
   reductions saved).  The polynomial starts as x*x + 1 from 2; whenever
   a cycle closes without a factor the constant is bumped and the search
   restarts, so the inputs on which x*x + 1 fails are still factored.
5. sigma is the product over prime powers p**e of (p**(e+1) - 1) // (p - 1),
   computed with Python's exact big integers (answers pass 2**64).

Everything is deterministic: fixed polynomial sequence, no randomness, no
clock, no network.  Standard library only, single file.
"""

import os
import sys
from math import gcd, isqrt, prod


def _primes_below(limit):
    """All primes below `limit`, from a small bytearray sieve."""
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit:step] = b"\x00" * ((limit - 1 - start) // step + 1)
    return [i for i in range(2, limit) if sieve[i]]


_SMALL_PRIMES = _primes_below(1000)
_SMALL_PRODUCT = prod(_SMALL_PRIMES)
# A leftover with no prime factor below 1000 and below this bound is prime.
_PRIME_BOUND = 1009 * 1009

_BASES_32 = (2, 7, 61)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for 0 <= n < 2**64 (deterministic Miller-Rabin)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    bases = _BASES_32 if n < 4294967296 else _BASES_64
    for a in bases:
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


def _rho(n):
    """A nontrivial factor of the odd composite n (Brent's Pollard rho)."""
    _gcd = gcd
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                take = r - k
                if take > 256:
                    take = 256
                for _ in range(take):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += 256
            r <<= 1
            if r > 1 << 22:
                g = n
                break
        if g == n:
            # The batch overshot: replay the last block step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _cube_root(n):
    """The exact cube root of n if n is a perfect cube, else None."""
    r = round(n ** (1.0 / 3.0))
    if r < 1:
        r = 1
    while (r + 1) ** 3 <= n:
        r += 1
    while r ** 3 > n:
        r -= 1
    return r if r ** 3 == n else None


def _factor_into(n, fac):
    """Add the prime factorisation of n to fac.

    Invariant: n has no prime factor below 1000 (small factors are stripped
    before this is called, and every sub-factor inherits the property).
    """
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m < _PRIME_BOUND:
            fac[m] = fac.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            sub = {}
            _factor_into(root, sub)
            for p, e in sub.items():
                fac[p] = fac.get(p, 0) + 2 * e
            continue
        cube = _cube_root(m)
        if cube is not None:
            sub = {}
            _factor_into(cube, sub)
            for p, e in sub.items():
                fac[p] = fac.get(p, 0) + 3 * e
            continue
        if is_prime(m):
            fac[m] = fac.get(m, 0) + 1
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)


def sigma(x):
    """The sum of all positive divisors of x, 1 and x included."""
    if x == 1:
        return 1
    fac = {}
    n = x
    g = gcd(n, _SMALL_PRODUCT)
    if g > 1:
        for p in _SMALL_PRIMES:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                g //= p
                if g == 1 or n == 1:
                    break
    if n > 1:
        _factor_into(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def _paths():
    """Input and output file paths.

    The grader mounts one test at /input/<id>.in and reads /output/<id>.out;
    grade-local's process driver passes the directories through
    MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR instead.  Two optional argv
    paths override both, for local testing only.
    """
    if len(sys.argv) >= 3:
        return sys.argv[1], sys.argv[2]
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(os.listdir(in_dir))
    in_name = names[0]
    for name in names:
        if name.endswith(".in"):
            in_name = name
            break
    stem = in_name[:-3] if in_name.endswith(".in") else in_name
    return os.path.join(in_dir, in_name), os.path.join(out_dir, stem + ".out")


def main():
    in_path, out_path = _paths()
    with open(in_path, "rb") as fh:
        values = list(map(int, fh.read().split()))
    count = values[0]
    cache = {}
    answers = []
    for x in values[1:1 + count]:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        answers.append(str(ans))
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()

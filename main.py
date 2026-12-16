#!/usr/bin/env python3
"""Prime factorization of up to 128 integers below 2^62.

Small-prime trial division first, then deterministic Miller-Rabin for
64-bit integers and Brent's Pollard rho for the hard remainder.
Duplicate inputs are cached. Reads /input/<id>.in and writes one line
of prime factors (non-decreasing, with multiplicity) per number to
/output/<id>.out.
"""
import math
import os
import random

# Primes below 1000 by a tiny sieve.
SMALL = []
_sieve = bytearray(b"\x01") * 1000
for _i in range(2, 1000):
    if _sieve[_i]:
        SMALL.append(_i)
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])


def is_prime(n):
    """Deterministic Miller-Rabin, exact for n < 2^64."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    """One nontrivial factor of composite n, by Brent's Pollard rho."""
    if n % 2 == 0:
        return 2
    rng = random.Random(n)
    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        m = 128
        g = r = q = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def main():
    # The only file in /input is the batch; answers mirror its name.
    name = os.listdir("/input")[0]
    nums = list(map(int, open("/input/" + name, "rb").read().split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            n = x
            fac = []
            for p in SMALL:
                if p * p > n:
                    break
                while n % p == 0:
                    fac.append(p)
                    n //= p
            if n > 1:
                rest = []
                factor(n, rest)
                fac += rest
            fac.sort()
            cache[x] = " ".join(map(str, fac))
        lines.append(cache[x])
    os.makedirs("/output", exist_ok=True)
    open("/output/" + name[:-2] + "out", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()

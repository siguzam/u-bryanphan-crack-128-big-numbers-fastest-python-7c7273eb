"""Crack 128 big numbers: fastest Python factorer.

Reads /input/<id>.in (N then N integers, each 2..2^62-1) and writes
prime factors in non-decreasing order, one line per number, to
/output/<id>.out. Method: trial division by primes under 1000,
deterministic Miller-Rabin for < 2^64, Pollard rho with Brent cycle
search and batched gcd. Results cached per distinct X. Stdlib only.
"""
import os
import sys
from math import gcd

SMALL = []
_sieve = bytearray(b"\x01") * 1000
for _i in range(2, 1000):
    if _sieve[_i]:
        SMALL.append(_i)
        step = _i
        start = _i * _i
        if start < 1000:
            _sieve[start:1000:step] = b"\x00" * ((999 - start) // step + 1)

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        if a % n == 0:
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


def pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    y = 2
    c = 1
    m = 128  # batched gcd: one gcd per 128 steps keeps rho fast in Python
    g = 1
    r = 1
    q = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += m
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g == n:
            return pollard_retry(n)
    return g


def pollard_retry(n):
    # Different polynomial if the first degenerates.
    y = 3
    c = 7
    g = 1
    while g == 1:
        y = (y * y + c) % n
        x = (y * y + c) % n
        g = gcd(abs(y - x), n)
        y = x
    return g if g != n else n


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


_cache = {}


def factors_of(x):
    got = _cache.get(x)
    if got is not None:
        return got
    out = []
    n = x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        rest = []
        factor(n, rest)
        out.extend(rest)
    out.sort()
    line = " ".join(map(str, out))
    _cache[x] = line
    return line


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in os.listdir(in_dir):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read().split()
        if not data:
            text = ""
        else:
            nums = [int(v) for v in data[1:1 + int(data[0])]]
            text = "\n".join(factors_of(x) for x in nums) + "\n"
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()

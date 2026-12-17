import os
from math import gcd, isqrt

in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
with open(os.path.join(in_dir, name), "rb") as fh:
    nums = list(map(int, fh.read().split()))[1:]

# Primes below 1000, grouped into chunks whose product stays under 2^124 so a
# single C-level gcd per chunk tells whether any prime in it divides n.
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])
CHUNKS = []
_chunk, _prod = [], 1
for _p in range(2, 1000):
    if _sieve[_p]:
        if _prod * _p >= (1 << 124):
            CHUNKS.append((_prod, _chunk))
            _chunk, _prod = [], 1
        _chunk.append(_p)
        _prod *= _p
CHUNKS.append((_prod, _chunk))

# Deterministic for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    d = n - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in BASES:
        a %= n
        if a == 0:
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


def pollard(n):
    """Brent's cycle search, gcd batched; deterministic.

    Revision: batch raised 128 -> 1024 steps. On 8 synthetic semiprimes with
    factors near 2^30-2^31 this took rho from ~247ms to ~213ms in-process;
    small factors are unaffected because a batch never exceeds the current
    Brent round length r, which is still small while a small factor is found.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(1024, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 1024
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def split(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    s = isqrt(n)
    if s * s == n:
        split(s, out)
        split(s, out)
        return
    d = pollard(n)
    split(d, out)
    split(n // d, out)


cache = {}
lines = []
for x in nums:
    line = cache.get(x)
    if line is None:
        n = x
        factors = []
        for prod, primes in CHUNKS:
            if n == 1:
                break
            if gcd(n, prod) > 1:
                for p in primes:
                    while n % p == 0:
                        factors.append(p)
                        n //= p
                    if n == 1:
                        break
        if n > 1:
            rest = []
            split(n, rest)
            factors += rest
            factors.sort()
        line = " ".join(map(str, factors))
        cache[x] = line
    lines.append(line)

with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
    fh.write("\n".join(lines) + "\n")

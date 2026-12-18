# Fastest Python factorer for up to 128 integers below 2^62.
#
# Strategy: one gcd against the primorial of the primes below 1000 strips
# every small factor at once; a deterministic Miller-Rabin test (the seven
# bases proven for all numbers below 2^64) decides primality; perfect
# squares are split through isqrt so prime powers keep their exponents;
# anything else composite goes to Pollard-Brent with batched gcds and
# deterministic restarts.  Factors are collected, sorted and printed.
from math import gcd, isqrt
from os import environ, listdir
from sys import stdin, stdout

# Sieve the primes below 1000 and their product (the primorial screen).
_flags = bytearray(b"\x01") * 1000
SMALL = []
PRIMORIAL = 1
for _i in range(2, 1000):
    if _flags[_i]:
        SMALL.append(_i)
        PRIMORIAL *= _i
        _flags[_i * _i :: _i] = b"\x00" * len(_flags[_i * _i :: _i])

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n has no factor < 1000)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def rho(n):
    """Pollard-Brent: return a nontrivial factor of composite n."""
    c = 1
    while True:
        y = c + 1
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(64, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    """Append the prime factors of n (no factor below 1000) to out."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        sub = []
        factor(r, sub)
        out += sub
        out += sub
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def factor_line(n):
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
    if n > 1:
        factor(n, out)
    out.sort()
    return " ".join(map(str, out))


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    cache = {}
    lines = []
    for n in nums[1 : 1 + nums[0]]:
        line = cache.get(n)
        if line is None:
            line = cache[n] = factor_line(n)
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    try:
        name = [f for f in listdir(in_dir) if f.endswith(".in")][0]
    except (OSError, IndexError):
        name = None
    if name is None:
        stdout.buffer.write(solve(stdin.buffer.read()))
    else:
        with open(in_dir + "/" + name, "rb") as fh:
            data = fh.read()
        out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        with open(out_dir + "/" + name[:-3] + ".out", "wb") as fh:
            fh.write(solve(data))


if __name__ == "__main__":
    main()

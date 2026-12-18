"""Fastest divisor-sum sigma(n) for 128-bit inputs.

Sigma is derived from the prime factorization via the multiplicative
formula prod (p^(e+1)-1)/(p-1). Factorization: primorial-gcd stripping
of small primes, deterministic Miller-Rabin (Sinclair bases), and
Pollard-Brent rho with batched gcd. Deterministic output.
"""
import os
from math import gcd, isqrt

def _primes(limit=1000):
    bs = bytearray(b'\x01') * (limit + 1)
    bs[0:2] = b'\x00\x00'
    for i in range(2, int(limit ** 0.5) + 1):
        if bs[i]:
            bs[i * i:limit + 1:i] = b'\x00' * (((limit - i * i) // i) + 1)
    return [i for i in range(limit + 1) if bs[i]]

PRIMES = _primes(1000)
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Deterministic Miller-Rabin bases for n < 2^64 (Sinclair set)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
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

def _pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = y * y % n + c
                if y >= n:
                    y -= n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 64:
                    lim = 64
                i = 0
                while i < lim:
                    step = lim - i
                    if step > 4:
                        step = 4
                    for _ in range(step):
                        y = y * y % n + c
                        if y >= n:
                            y -= n
                        q *= (x - y if x > y else y - x)
                    q %= n
                    i += step
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = ys * ys % n + c
                if ys >= n:
                    ys -= n
                g = gcd(x - ys if x > ys else ys - x, n)
            if g == n:
                c += 1
                continue
        return g

def _factor_into(n, out):
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = _pollard(m)
        stack.append(d)
        stack.append(m // d)

def factor(n):
    out = []
    if n < 2:
        return out
    if gcd(n, PRIMORIAL) > 1:
        for p in PRIMES:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return out
    if n > 1:
        _factor_into(n, out)
    out.sort()
    return out

def sigma(n):
    if n < 2:
        return n
    if is_prime(n):
        return n + 1
    facs = factor(n)
    total = 1
    i = 0
    L = len(facs)
    while i < L:
        p = facs[i]
        e = 1
        i += 1
        while i < L and facs[i] == p:
            e += 1
            i += 1
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total

def solve_file(in_path, out_path, mode):
    data = open(in_path, 'rb').read().split()
    if not data:
        open(out_path, 'w').close()
        return
    nums = list(map(int, data))
    cnt = nums[0]
    vals = nums[1:1 + cnt] if len(nums) > cnt else nums[1:]
    lines = []
    if mode == 'crack':
        for v in vals:
            lines.append(' '.join(map(str, factor(v))))
    else:
        for v in vals:
            lines.append(str(sigma(v)))
    with open(out_path, 'w') as f:
        f.write('\n'.join(lines) + '\n')

def main(mode):
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    done = False
    if os.path.isdir(in_dir):
        os.makedirs(out_dir, exist_ok=True)
        for name in sorted(os.listdir(in_dir)):
            if name.endswith('.in'):
                solve_file(os.path.join(in_dir, name),
                           os.path.join(out_dir, name[:-3] + '.out'), mode)
                done = True
    if not done:
        import sys
        if len(sys.argv) >= 3:
            solve_file(sys.argv[1], sys.argv[2], mode)

main("sigma")

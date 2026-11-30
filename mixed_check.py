#!/usr/bin/env python3
"""
Independent check of OEIS A060355 direction: 3-full m with m+1 2-full.

Enumeration of 3-full m <= N (streaming), then a 2-fullness test on m+1:
  - quick rejection by small primes (2..97)
  - Miller-Rabin + Brent-Pollard rho full factorization
"""
import sys
import time
from array import array
from math import gcd

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
P = 1
for p in SMALL:
    P *= p * p

MR_BASES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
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
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        f = lambda x: (x * x + c) % n
        x = y = 2
        d = 1
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = gcd(abs(x - y), n)
        if d != n:
            return d
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def is_2_full(x):
    d = gcd(x, P)
    if d != 1:
        for p in SMALL:
            if d % p == 0 and x % (p * p) != 0:
                return False
    fs = []
    factor(x, fs)
    fs.sort()
    i = 0
    while i < len(fs):
        j = i
        while j < len(fs) and fs[j] == fs[i]:
            j += 1
        if j - i < 2:
            return False
        i = j
    return True


def spf_array(limit):
    spf = array('i', range(limit + 1))
    i = 2
    while i * i <= limit:
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
        i += 1
    return spf


def main(N):
    t0 = time.time()
    Amax = int(round(N ** (1 / 3)))
    while (Amax + 1) ** 3 <= N:
        Amax += 1
    while Amax ** 3 > N:
        Amax -= 1
    spf = spf_array(Amax)
    hits = []
    checked = 0
    for A in range(1, Amax + 1):
        a3 = A * A * A
        if a3 > N:
            break
        primes = []
        x = A
        while x > 1:
            p = spf[x]
            primes.append(p)
            while x % p == 0:
                x //= p
        res = [1]
        for p in primes:
            prev = res
            res = []
            pp = p * p
            for d in prev:
                res.append(d)
                res.append(d * p)
                res.append(d * pp)
        lim = N // a3
        for R in res:
            if R <= lim:
                m = a3 * R
                checked += 1
                if is_2_full(m + 1):
                    hits.append(m)
                    print(f"  HIT m={m} m+1={m+1}", flush=True)
        if A % 2000000 == 0:
            print(f"  A={A} checked={checked} hits={hits} {time.time()-t0:.0f}s", flush=True)
    print(f"N={N:,} checked={checked:,} time={time.time()-t0:.0f}s")
    print(f"hits: {hits}")


if __name__ == "__main__":
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 16)

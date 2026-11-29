#!/usr/bin/env python3
"""
Enumerate every 3-full (cube-full) integer up to N and look for consecutive pairs.

n is 3-full iff p^3 | n for every prime p | n.

Unique decomposition: n = A^3 * R with
    A = prod p^floor(e_p/3),  R = prod p^(e_p mod 3)
so R is cube-free, every prime of R divides A, and R | rad(A)^2.
Conversely every A^3 * R with R | rad(A)^2 is 3-full, so

    { n <= N : n 3-full } = { A^3 * R <= N : R | rad(A)^2 }

is a complete, duplicate-free enumeration. Pure standard library; no numpy.
Storage is uint64, so N must stay below 2^64.
"""
import sys
from array import array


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


def enumerate_cube_full(N):
    Amax = int(round(N ** (1 / 3)))
    while (Amax + 1) ** 3 <= N:
        Amax += 1
    while Amax ** 3 > N:
        Amax -= 1
    spf = spf_array(Amax)
    out = array('Q')
    append = out.append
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
            for d in prev:
                res.append(d)
                res.append(d * p)
                res.append(d * p * p)
        lim = N // a3
        for R in res:
            if R <= lim:
                append(a3 * R)
    return sorted(out)


def main(N):
    a = enumerate_cube_full(N)
    print(f"N = {N:,}")
    print(f"3-full count = {len(a):,}")
    print(f"largest       = {a[-1]:,}")
    pairs = 0
    for i in range(1, len(a)):
        if a[i] - a[i - 1] == 1:
            pairs += 1
            if pairs <= 20:
                print("   PAIR:", a[i - 1], a[i])
    print(f"consecutive pairs = {pairs}")


if __name__ == "__main__":
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**18)

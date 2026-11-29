#!/usr/bin/env python3
"""Gap statistics for 3-full (cube-full) integers up to N. Pure standard library."""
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
    n = len(a)
    d = [a[i] - a[i - 1] for i in range(1, n)]
    print(f"N = {N:,}")
    print(f"count = {n:,}")
    print(f"largest = {a[-1]:,}")
    print(f"min gap = {min(d)}")
    mx = max(d)
    print(f"max gap = {mx:,} at {a[d.index(mx)]:,}")
    ds = sorted(d)
    print(f"median gap = {ds[len(ds)//2]:,}")
    print("gaps <= 6:")
    for i, g in enumerate(d):
        if g <= 6:
            print(f"    {a[i]} -> {a[i+1]}  (gap {g})")
    print(f"consecutive pairs (gap 1) = {sum(1 for g in d if g == 1)}")


if __name__ == "__main__":
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**18)

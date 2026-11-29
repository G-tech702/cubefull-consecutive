#!/usr/bin/env python3
"""Extend the 3-full consecutive-pair search to 1e22 (needs >2^64, so Python ints)."""
import sys
import time
from array import array


def spf_array(limit):
    spf = array('i', range(limit + 1))
    i = 2
    while i * i <= limit:
        if spf[i] == i:
            step = i
            start = i * i
            for j in range(start, limit + 1, step):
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
    print(f"N={N} Amax={Amax}", flush=True)
    spf = spf_array(Amax)
    print(f"spf done {time.time()-t0:.1f}s", flush=True)
    vals = []
    ap = vals.append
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
            pp = p * p
            prev = res
            res = []
            for d in prev:
                res.append(d)
                res.append(d * p)
                res.append(d * pp)
        lim = N // a3
        for R in res:
            if R <= lim:
                ap(a3 * R)
        if A % 2000000 == 0:
            print(f"  A={A} vals={len(vals)} {time.time()-t0:.1f}s", flush=True)
    print(f"enumerated {len(vals)} in {time.time()-t0:.1f}s", flush=True)
    vals.sort()
    print(f"sorted {time.time()-t0:.1f}s", flush=True)
    pairs = 0
    below = 0
    for i in range(1, len(vals)):
        d = vals[i] - vals[i - 1]
        if d == 1:
            pairs += 1
            print("PAIR", vals[i - 1], vals[i], flush=True)
        if d < 3:
            below += 1
    print(f"count={len(vals)} largest={vals[-1]} consecutive_pairs={pairs} gaps<3={below}")
    print(f"total {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main(int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**22)

#!/usr/bin/env python3
"""Extra census: small gaps for 3-full to 1e22, and consecutive pairs for 4-full / 5-full."""
import time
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


def enum_k_full(N, k):
    """n = A^k * R, R | rad(A)^(k-1); exponents of R in 0..k-1, primes of R divide A."""
    Amax = int(round(N ** (1 / k)))
    while (Amax + 1) ** k <= N:
        Amax += 1
    while Amax ** k > N:
        Amax -= 1
    spf = spf_array(Amax) if Amax > 1 else array('i', [0, 1])
    vals = []
    ap = vals.append
    for A in range(1, Amax + 1):
        ak = A ** k
        if ak > N:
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
                t = d
                for _ in range(k):
                    res.append(t)
                    t *= p
        lim = N // ak
        for R in res:
            if R <= lim:
                ap(ak * R)
    vals.sort()
    return vals


def census(vals, label, max_gap_report):
    n = len(vals)
    pairs = 0
    small = []
    ming = None
    for i in range(1, n):
        g = vals[i] - vals[i - 1]
        if g == 1:
            pairs += 1
            print(f"  {label} PAIR {vals[i-1]} {vals[i]}", flush=True)
        if g <= max_gap_report:
            small.append((vals[i - 1], vals[i], g))
        if ming is None or g < ming:
            ming = g
    print(f"{label}: count={n} largest={vals[-1]} consecutive_pairs={pairs} min_gap={ming}", flush=True)
    print(f"{label}: gaps <= {max_gap_report}: {len(small)}")
    for a, b, g in small[:40]:
        print(f"    {a} -> {b} (gap {g})")
    return pairs


t0 = time.time()

v3 = enum_k_full(10 ** 22, 3)
print(f"[3-full 1e22] enumerated {len(v3)} in {time.time()-t0:.0f}s", flush=True)
census(v3, "3full", 12)
del v3
print(f"--- {time.time()-t0:.0f}s ---", flush=True)

v4 = enum_k_full(10 ** 24, 4)
census(v4, "4full-1e24", 12)
del v4
print(f"--- {time.time()-t0:.0f}s ---", flush=True)

v5 = enum_k_full(10 ** 30, 5)
census(v5, "5full-1e30", 12)
print(f"total {time.time()-t0:.0f}s")

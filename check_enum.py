import sys
from math import gcd

sys.path.insert(0, r"D:\powershell\cubefull-consecutive")
from cubefull_extra import enum_k_full


def spf_small(n):
    s = list(range(n + 1))
    i = 2
    while i * i <= n:
        if s[i] == i:
            for j in range(i * i, n + 1, i):
                if s[j] == j:
                    s[j] = i
        i += 1
    return s


def is_k_full(m, k, spf):
    x = m
    while x > 1:
        p = spf[x]
        e = 0
        while x % p == 0:
            x //= p
            e += 1
        if e < k:
            return False
    return True


N = 2_000_000
spf = spf_small(N)
for k in (3, 4, 5):
    brute = set()
    for m in range(1, N + 1):
        if is_k_full(m, k, spf):
            brute.add(m)
    enum = set(enum_k_full(N, k))
    missing = brute - enum
    extra = enum - brute
    print(f"k={k} brute={len(brute)} enum={len(enum)} missing={len(missing)} extra={sorted(extra)[:5]}")

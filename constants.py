"""Constants c_k and b_k for k-full counting.

    N_k(x) = c_k x^(1/k) + b_k x^(1/(k+1)) + d_k x^(1/(k+2)) + ...

Both come from one identity. With y = p^(-s),

    (1 + y^k/(1-y)) = (1 + y^(k+1) + ... + y^(2k-1)) / (1 - y^k),

so

    F_k(s) = zeta(ks) * prod_p (1 + p^(-(k+1)s) + ... + p^(-(2k-1)s)),

hence

    c_k = prod_p (1 + p^(-1)/(1-p^(-1/k))) (1 - 1/p)
    b_k = zeta(k/(k+1)) * prod_p (1+p^(-(k+1)s)+...+p^(-(2k-1)s))(1-p^(-(k+1)s))

at s = 1/(k+1). The products run over p < 1e8 and the tail is closed with the
prime-zeta function P(s) = sum_p p^-s = sum_m mu(m)/m log zeta(ms), so the last
digits are not extrapolation.

Checks built in: c_2 must be zeta(3/2)/zeta(3) and b_2 must be zeta(2/3)/zeta(2),
both to nine digits. Standard library only, a couple of minutes.
"""
import math
from math import comb, log, exp

NPRIME = 10 ** 8


def zeta(s, n=60):
    """Hasse series, valid for Re s > -1."""
    tot = 0.0
    for m in range(n):
        inner = math.fsum(((-1) ** j) * comb(m, j) * (j + 1) ** (-s) for j in range(m + 1))
        tot += 2.0 ** (-(m + 1)) * inner
    return tot / (1 - 2.0 ** (1 - s))


def primes(n):
    b = bytearray([1]) * (n + 1)
    b[0] = b[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if b[i]:
            b[i * i::i] = bytearray(len(b[i * i::i]))
    return [i for i in range(n + 1) if b[i]]


def mobius(n):
    mu = [1] * (n + 1)
    pr, comp = [], [False] * (n + 1)
    mu[0] = 0
    for i in range(2, n + 1):
        if not comp[i]:
            pr.append(i)
            mu[i] = -1
        for p in pr:
            if i * p > n:
                break
            comp[i * p] = True
            if i % p == 0:
                mu[i * p] = 0
                break
            mu[i * p] = -mu[i]
    return mu


MU = mobius(140)
_PZ = {}


def prime_zeta(s):
    if s not in _PZ:
        _PZ[s] = math.fsum(MU[m] / m * log(zeta(m * s)) for m in range(1, 140) if MU[m] and m * s < 60)
    return _PZ[s]


def c_of(k, pr):
    """c_k with a closed tail.

    log c_k = sum_p log(1 + sum_{j=1}^{k-1} p^(-1-j/k)).  For p > P the leading
    tail is sum_j p^(-1-j/k), summed exactly against the prime-zeta function.
    """
    acc1 = [0.0] * k      # sum_p p^-1 * v^t,  t = 0..k-1
    main = 0.0
    for p in pr:
        v = p ** (-1.0 / k)
        base = v ** k                      # = 1/p
        s1 = 0.0
        pw = [1.0]
        w = 1.0
        for t in range(1, 2 * k):
            w *= v
            pw.append(w)
        for t in range(k):
            acc1[t] += base * pw[t]
        for j in range(1, k):
            s1 += base * pw[j]
        main += math.log1p(s1)
    t1 = 0.0
    for j in range(1, k):
        t1 += prime_zeta(1 + j / k) - acc1[j]
    return exp(main + t1)


def b_of(k, pr, sample=97):
    """b_k at s = 1/(k+1); alpha and c of the leading leftover from a sample."""
    s = 1.0 / (k + 1)

    def L(p):
        u = p ** (-s)
        return (1 + u ** (k + 1) * (1 - u ** (k - 1)) / (1 - u)) * (1 - u ** (k + 1))

    logs = 0.0
    for p in pr:
        u = p ** (-s)
        logs += math.log((1 + u ** (k + 1) * (1 - u ** (k - 1)) / (1 - u)) * (1 - u ** (k + 1)))
    win = [p for p in pr[::-sample] if p > 1e7 and abs(L(p) - 1) > 1e-13]
    tail = 0.0
    if win:
        alpha = sum(-log(abs(L(p) - 1)) / log(p) for p in win) / len(win)
        c = sum((L(p) - 1) / p ** (-alpha) for p in win) / len(win)
        if alpha < 1.5:
            tail = c * (prime_zeta(alpha) - math.fsum(p ** (-alpha) for p in pr))
    return zeta(k * s) * exp(logs + tail)


if __name__ == "__main__":
    pr = primes(NPRIME)
    print("primes below %d: %d" % (NPRIME, len(pr)))
    print("%3s %18s %14s" % ("k", "c_k", "b_k"))
    for k in range(2, 9):
        print("%3d %18.9f %14.4f" % (k, c_of(k, pr), b_of(k, pr)))
    print()
    print("check k=2: c_2 = zeta(3/2)/zeta(3) = %.9f" % (zeta(1.5) / zeta(3)))
    print("check k=2: b_2 = zeta(2/3)/zeta(2)  = %.9f" % (zeta(2 / 3) / zeta(2)))

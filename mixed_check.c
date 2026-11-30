#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static inline u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }

static u64 powmod(u64 a, u64 d, u64 m) {
    u64 r = 1; a %= m;
    while (d) { if (d & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); d >>= 1; }
    return r;
}

static int is_prime(u64 n) {
    if (n < 2) return 0;
    static const u64 small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n % small[i] == 0) return n == small[i]; }
    u64 d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod(small[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

static u64 rho(u64 n) {
    if ((n & 1) == 0) return 2;
    if (n % 3 == 0) return 3;
    for (u64 c = 1; ; c++) {
        u64 x = 2, y = 2, d = 1;
        while (d == 1) {
            x = (mulmod(x, x, n) + c) % n;
            y = (mulmod(y, y, n) + c) % n;
            y = (mulmod(y, y, n) + c) % n;
            u64 diff = x > y ? x - y : y - x;
            u64 a = diff, b = n;
            while (b) { u64 t = a % b; a = b; b = t; }
            d = a;
        }
        if (d != n) return d;
    }
}

static void factor(u64 n, u64 *out, int *cnt) {
    if (n == 1) return;
    if (is_prime(n)) { out[(*cnt)++] = n; return; }
    u64 d = rho(n);
    factor(d, out, cnt);
    factor(n / d, out, cnt);
}

static int cmp_u64(const void *a, const void *b) {
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : (x > y);
}

static u64 smallp[1300]; static int nsp = 0;

static void init_small(void) {
    for (u64 p = 2; p <= 10000; p++) {
        int pr = 1;
        for (u64 q = 2; q * q <= p; q++) if (p % q == 0) { pr = 0; break; }
        if (pr) smallp[nsp++] = p;
    }
}

static int two_full(u64 n) {
    for (int i = 0; i < nsp; i++) {
        u64 p = smallp[i];
        if (p * p > n) break;
        if (n % p == 0) {
            int c = 0;
            while (n % p == 0) { n /= p; c++; }
            if (c < 2) return 0;
        }
    }
    if (n == 1) return 1;
    if (is_prime(n)) return 0;
    u64 fs[64]; int cnt = 0;
    factor(n, fs, &cnt);
    qsort(fs, cnt, sizeof(u64), cmp_u64);
    int i = 0;
    while (i < cnt) {
        int j = i;
        while (j < cnt && fs[j] == fs[i]) j++;
        if (j - i < 2) return 0;
        i = j;
    }
    return 1;
}

static uint32_t *spf;
static void build_spf(uint32_t lim) {
    spf = malloc((size_t)(lim + 1) * sizeof(uint32_t));
    for (uint32_t i = 0; i <= lim; i++) spf[i] = i;
    for (uint32_t i = 2; (u64)i * i <= lim; i++)
        if (spf[i] == i)
            for (u64 j = (u64)i * i; j <= lim; j += i)
                if (spf[j] == j) spf[j] = (uint32_t)i;
}

int main(int argc, char **argv) {
    u64 N = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000000000000000ULL;
    init_small();
    u64 Amax = 1; while ((u128)(Amax + 1) * (Amax + 1) * (Amax + 1) <= N) Amax++;
    build_spf((uint32_t)Amax);
    u64 checked = 0; int hits = 0;
    u64 primes[16];
    static u64 Ra[1 << 20], Rb[1 << 20];
    for (u64 A = 1; A <= Amax; A++) {
        u128 a3 = (u128)A * A * A;
        if (a3 > N) break;
        int k = 0; uint64_t x = A;
        while (x > 1) { uint32_t p = spf[x]; primes[k++] = p; while (x % p == 0) x /= p; }
        u64 lim = (u64)(N / a3);
        u64 *cur = Ra, *nxt = Rb;
        cur[0] = 1; int nr = 1;
        for (int i = 0; i < k; i++) {
            u64 p = primes[i]; int nn = 0;
            for (int t = 0; t < nr; t++) {
                u64 base = cur[t];
                u64 v1 = base * p, v2 = base * p * p;
                nxt[nn++] = base;
                if (v1 <= lim) nxt[nn++] = v1;
                if (v2 <= lim) nxt[nn++] = v2;
            }
            nr = nn;
            u64 *tmp = cur; cur = nxt; nxt = tmp;
        }
        for (int t = 0; t < nr; t++) {
            u64 m = (u64)(a3 * cur[t]);
            checked++;
            if (two_full(m + 1)) { hits++; printf("HIT m=%llu m+1=%llu\n", (unsigned long long)m, (unsigned long long)(m+1)); }
        }
        if (A % 2000000 == 0) fprintf(stderr, "A=%llu checked=%llu %.0fs\n", (unsigned long long)A, (unsigned long long)checked, (double)clock()/CLOCKS_PER_SEC);
    }
    printf("N=%llu checked=%llu hits=%d time=%.1fs\n", (unsigned long long)N, (unsigned long long)checked, hits, (double)clock()/CLOCKS_PER_SEC);
    return 0;
}

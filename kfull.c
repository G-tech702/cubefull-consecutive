#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static int parse_u128(const char *s, u128 *out) {
    u128 v = 0;
    for (; *s; s++) { if (*s < 48 || *s > 57) return 0; v = v * 10 + (u128)(*s - 48); }
    *out = v; return 1;
}

static void print_u128(u128 v, char *buf) {
    char tmp[64]; int n = 0;
    if (v == 0) { strcpy(buf, "0"); return; }
    while (v) { tmp[n++] = (char)(48 + (int)(v % 10)); v /= 10; }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    buf[n] = 0;
}

static u128 ipow(u128 a, int k) { u128 r = 1; for (int i = 0; i < k; i++) { u128 hi; if (__builtin_mul_overflow(r, a, &hi)) return (u128)-1; r = hi; } return r; }

static u128 kth_root(u128 N, int k) {
    u128 lo = 1, hi = 1;
    while (ipow(hi + 1, k) <= N) hi *= 2;
    while (lo < hi) {
        u128 mid = lo + (hi - lo + 1) / 2;
        if (ipow(mid, k) <= N) lo = mid; else hi = mid - 1;
    }
    return lo;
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

static int cmp128(const void *a, const void *b) {
    u128 x = *(const u128 *)a, y = *(const u128 *)b;
    return x < y ? -1 : (x > y);
}

#define CAP (1 << 20)

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: kfull <k> <N>\n"); return 1; }
    int k = atoi(argv[1]);
    u128 N; parse_u128(argv[2], &N);
    u64 Amax = (u64)kth_root(N, k);
    fprintf(stderr, "k=%d Amax=%llu\n", k, (unsigned long long)Amax);
    build_spf((uint32_t)Amax);
    size_t cap = 1 << 22, cnt = 0;
    u128 *v = malloc(cap * sizeof(u128));
    static u128 Ra[CAP], Rb[CAP];
    u64 primes[16];
    for (u64 A = 1; A <= Amax; A++) {
        u128 ak = ipow(A, k);
        if (ak > N) break;
        int np = 0; u64 x = A;
        while (x > 1) { uint32_t p = spf[x]; primes[np++] = p; while (x % p == 0) x /= p; }
        u128 lim = N / ak;
        u128 *cur = Ra, *nxt = Rb; cur[0] = 1; int nr = 1;
        for (int i = 0; i < np; i++) {
            u128 p = primes[i]; int nn = 0;
            for (int t = 0; t < nr; t++) {
                u128 base = cur[t], pw = base;
                for (int e = 0; e < k && nn < CAP; e++) {
                    nxt[nn++] = pw;
                    pw *= p;
                    if (pw > lim) break;
                }
            }
            nr = nn; u128 *tmp = cur; cur = nxt; nxt = tmp;
        }
        for (int t = 0; t < nr; t++) {
            u128 m = ak * cur[t];
            if (m > N) continue;
            if (cnt == cap) { cap *= 2; v = realloc(v, cap * sizeof(u128)); }
            v[cnt++] = m;
        }
        if ((A & 0xFFFFFF) == 0) fprintf(stderr, "  A=%llu cnt=%zu %.0fs\n", (unsigned long long)A, cnt, (double)clock()/CLOCKS_PER_SEC);
    }
    fprintf(stderr, "enumerated %zu %.0fs, sorting...\n", cnt, (double)clock()/CLOCKS_PER_SEC);
    qsort(v, cnt, sizeof(u128), cmp128);
    int pairs = 0, small = 0; u128 mingap = 0, maxgap = 0; u128 ma = 0, mb = 0; char b1[64], b2[64];
    for (size_t i = 1; i < cnt; i++) {
        u128 g = v[i] - v[i - 1];
        if (i == 1) mingap = g;
        if (g < mingap) mingap = g;
        if (g > maxgap) { maxgap = g; ma = v[i - 1]; mb = v[i]; }
        if (g == 1) { pairs++; print_u128(v[i - 1], b1); print_u128(v[i], b2); printf("PAIR %s %s\n", b1, b2); }
        if (g <= 12) { small++; print_u128(v[i - 1], b1); print_u128(v[i], b2); printf("SMALL %s %s gap=%llu\n", b1, b2, (unsigned long long)g); }
    }
    print_u128(ma, b1); print_u128(mb, b2);
    printf("MAXGAP %s %s gap=", b1, b2); print_u128(maxgap, b1); printf("%s\n", b1);
    print_u128((u128)cnt, b1); print_u128(mingap, b2);
    printf("RESULT k=%d count=%s min_gap=%s pairs=%d small_le_12=%d time=%.0fs\n", k, b1, b2, pairs, small, (double)clock() / CLOCKS_PER_SEC);
    return 0;
}

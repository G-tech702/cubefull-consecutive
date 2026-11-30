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
    if (!v) { strcpy(buf, "0"); return; }
    while (v) { tmp[n++] = (char)(48 + (int)(v % 10)); v /= 10; }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    buf[n] = 0;
}
static u128 ipow(u128 a, int k) {
    u128 r = 1;
    for (int i = 0; i < k; i++) { u128 t; if (__builtin_mul_overflow(r, a, &t)) return (u128)-1; r = t; }
    return r;
}
static u128 kth_root(u128 N, int k) {
    u128 lo = 1, hi = 1;
    while (ipow(hi + 1, k) <= N) hi *= 2;
    while (lo < hi) { u128 mid = lo + (hi - lo + 1) / 2; if (ipow(mid, k) <= N) lo = mid; else hi = mid - 1; }
    return lo;
}
static int cmp128(const void *a, const void *b) {
    u128 x = *(const u128 *)a, y = *(const u128 *)b;
    return x < y ? -1 : (x > y);
}

#define MAXRUN 1024
#define RBUF 8192

typedef struct { FILE *f; u128 buf[RBUF]; size_t pos, len; int done; } Run;

typedef struct { u128 val; int run; } Node;
static Node heap[MAXRUN];
static int hn = 0;
static void hpush(Node nd) {
    int i = hn++;
    heap[i] = nd;
    while (i > 0) { int p = (i - 1) / 2; if (heap[p].val <= heap[i].val) break;
        Node t = heap[p]; heap[p] = heap[i]; heap[i] = t; i = p; }
}
static Node hpop(void) {
    Node top = heap[0]; heap[0] = heap[--hn];
    int i = 0;
    for (;;) { int l = 2*i + 1, r = l + 1, s = i;
        if (l < hn && heap[l].val < heap[s].val) s = l;
        if (r < hn && heap[r].val < heap[s].val) s = r;
        if (s == i) break;
        Node t = heap[s]; heap[s] = heap[i]; heap[i] = t; i = s; }
    return top;
}
static int rnext(Run *r, u128 *out) {
    if (r->pos == r->len) {
        if (r->done) return 0;
        r->len = fread(r->buf, sizeof(u128), RBUF, r->f);
        r->pos = 0;
        if (r->len == 0) { r->done = 1; return 0; }
    }
    *out = r->buf[r->pos++];
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: kfull_ext <k> <N> <chunk_vals>\n"); return 1; }
    int k = atoi(argv[1]);
    u128 N; parse_u128(argv[2], &N);
    size_t chunk = (size_t)strtoull(argv[3], NULL, 10);
    u64 Amax = (u64)kth_root(N, k);
    fprintf(stderr, "k=%d Amax=%llu chunk=%zu\n", k, (unsigned long long)Amax, chunk);

    uint16_t *spf = calloc((size_t)Amax + 1, sizeof(uint16_t));
    for (u64 i = 2; i * i <= Amax; i++)
        if (spf[i] == 0)
            for (u64 j = i * i; j <= Amax; j += i)
                if (spf[j] == 0) spf[j] = (uint16_t)i;

    u128 *buf = malloc(chunk * sizeof(u128));
    size_t bn = 0, total = 0;
    int runs = 0;
    static Run R[MAXRUN];
    static u128 Ra[1 << 20], Rb[1 << 20];
    u64 primes[16];
    char name[256];

    for (u64 A = 1; A <= Amax; A++) {
        u128 ak = ipow(A, k);
        if (ak > N) break;
        int np = 0; u64 x = A;
        while (x > 1) {
            uint32_t p = spf[x] ? spf[x] : (uint32_t)x;
            primes[np++] = p;
            while (x % p == 0) x /= p;
        }
        u128 lim = N / ak;
        u128 *cur = Ra, *nxt = Rb; cur[0] = 1; int nr = 1;
        for (int i = 0; i < np; i++) {
            u128 p = primes[i]; int nn = 0;
            for (int t = 0; t < nr; t++) {
                u128 pw = cur[t];
                for (int e = 0; e < k && nn < (1 << 20); e++) {
                    nxt[nn++] = pw; pw *= p; if (pw > lim) break;
                }
            }
            nr = nn; u128 *tp = cur; cur = nxt; nxt = tp;
        }
        for (int t = 0; t < nr; t++) {
            u128 m = ak * cur[t];
            if (m > N) continue;
            buf[bn++] = m;
            if (bn == chunk) {
                qsort(buf, bn, sizeof(u128), cmp128);
                sprintf(name, "runs/r%04d.bin", runs);
                FILE *f = fopen(name, "wb");
                fwrite(buf, sizeof(u128), bn, f); fclose(f);
                total += bn; bn = 0; runs++;
                fprintf(stderr, "  run %d written, total %zu, A=%llu %.0fs\n", runs, total, (unsigned long long)A, (double)clock()/CLOCKS_PER_SEC);
                if (runs >= MAXRUN) { fprintf(stderr, "too many runs\n"); return 1; }
            }
        }
    }
    if (bn) {
        qsort(buf, bn, sizeof(u128), cmp128);
        sprintf(name, "runs/r%04d.bin", runs);
        FILE *f = fopen(name, "wb"); fwrite(buf, sizeof(u128), bn, f); fclose(f);
        total += bn; bn = 0; runs++;
    }
    free(buf); free(spf);
    fprintf(stderr, "enumerated %zu in %d runs, %.0fs; merging\n", total, runs, (double)clock()/CLOCKS_PER_SEC);

    for (int i = 0; i < runs; i++) {
        sprintf(name, "runs/r%04d.bin", i);
        R[i].f = fopen(name, "rb"); R[i].pos = R[i].len = 0; R[i].done = 0;
        u128 v; if (rnext(&R[i], &v)) { Node nd = { v, i }; hpush(nd); }
    }
    u128 prev = 0, mingap = 0, maxgap = 0, ma = 0, mb = 0;
    size_t seen = 0; int pairs = 0, small = 0; char b1[64], b2[64];
    while (hn) {
        Node nd = hpop();
        if (seen) {
            u128 g = nd.val - prev;
            if (seen == 1) mingap = g;
            if (g < mingap) mingap = g;
            if (g > maxgap) { maxgap = g; ma = prev; mb = nd.val; }
            if (g == 1) { pairs++; print_u128(prev, b1); print_u128(nd.val, b2); printf("PAIR %s %s\n", b1, b2); }
            if (g <= 12) { small++; print_u128(prev, b1); print_u128(nd.val, b2);
                printf("SMALL %s %s gap=", b1, b2); print_u128(g, b1); printf("%s\n", b1); }
        }
        prev = nd.val; seen++;
        u128 nx; if (rnext(&R[nd.run], &nx)) { Node m2 = { nx, nd.run }; hpush(m2); }
    }
    print_u128(ma, b1); print_u128(mb, b2);
    printf("MAXGAP %s %s gap=", b1, b2); print_u128(maxgap, b1); printf("%s\n", b1);
    print_u128((u128)seen, b1); print_u128(mingap, b2);
    printf("RESULT k=%d count=%s min_gap=%s pairs=%d small_le_12=%d runs=%d time=%.0fs\n",
           k, b1, b2, pairs, small, runs, (double)clock()/CLOCKS_PER_SEC);
    return 0;
}


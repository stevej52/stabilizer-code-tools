/* mitmg.c: same proof as mitm.c ("no harmful string of weight <= a + b"), done in an order that keeps the table
 * small while most of the look-ups happen.  Written 28 Dec 2026 (VERIFY-ALL, second session).
 *
 *   mitmg <tables.bin> a b [threads]
 *
 * Errors of weight <= b are put in the table by their lowest site, from site n-1 down to site 0 (the identity
 * first).  Before the sites j are added, every error e1 of weight exactly a whose highest site is j is looked up:
 * at that moment the table holds exactly the errors of weight <= b whose sites are all above j.  At the end every
 * error of weight <= a-1 is looked up in the full table.
 * Why this catches every harmful string e of weight w <= a + b: if w <= a-1, e itself is looked up at the end and
 * meets the identity's syndrome class.  Otherwise let e1 be the a lowest sites of e and e2 the rest (weight
 * w - a <= b, all sites above e1's highest site j, or the identity): e2's syndrome class is in the table when e1 is
 * looked up.  As in mitm.c the table keeps one representative per syndrome and, when a second error with the same
 * syndrome arrives, compares their logical bits (a difference is a harmful string of weight <= 2b); so a hit whose
 * logical bits differ from the representative's is a harmful string of weight <= a + b, and no such hit means none
 * exists.  "Harmful" uses the full logical bits (products with a basis of 2k logicals), not a hash.
 * Every count (errors put in, errors looked up) is checked against the binomial totals.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <sys/mman.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef W1
#define W1 1
#endif
#define MAXW2 8
#define MAXA 8

static int n, r, L, W2;
static uint64_t *SYN, *LOG;
typedef struct { uint64_t key[W1]; uint64_t rep; } slot_t;
static slot_t *T;
static uint64_t cap, mask, used;
#define EMPTY 0xFFFFFFFFFFFFFFFFULL

static uint64_t pack(int w, const int *site, const int *pa) {
    uint64_t v = (uint64_t)w << 60;
    for (int i = 0; i < w; i++) v |= ((uint64_t)(site[i] & 255) | ((uint64_t)pa[i] << 8)) << (10 * i);
    return v;
}
static int unpack(uint64_t v, int *site, int *pa) {
    int w = (int)(v >> 60);
    for (int i = 0; i < w; i++) { uint64_t c = (v >> (10 * i)) & 1023; site[i] = (int)(c & 255); pa[i] = (int)(c >> 8); }
    return w;
}
static inline uint64_t hsh(const uint64_t *s) {
    uint64_t h = s[0] * 0x9E3779B97F4A7C15ULL;
#if W1 > 1
    h ^= s[1] * 0xC2B2AE3D27D4EB4FULL;
#endif
    h ^= h >> 29;
    return h;
}
static inline int keyeq(const uint64_t *a, const uint64_t *b) {
#if W1 > 1
    return a[0] == b[0] && a[1] == b[1];
#else
    return a[0] == b[0];
#endif
}
static void logbits(int w, const int *site, const int *pa, uint64_t *out) {
    for (int j = 0; j < W2; j++) out[j] = 0;
    for (int i = 0; i < w; i++) { const uint64_t *c = LOG + (uint64_t)(site[i] * 3 + pa[i]) * W2; for (int j = 0; j < W2; j++) out[j] ^= c[j]; }
}
static void synbits(int w, const int *site, const int *pa, uint64_t *out) {
    for (int j = 0; j < W1; j++) out[j] = 0;
    for (int i = 0; i < w; i++) { const uint64_t *c = SYN + (uint64_t)(site[i] * 3 + pa[i]) * W1; for (int j = 0; j < W1; j++) out[j] ^= c[j]; }
}
static int sumweight(int w1, const int *s1, const int *p1, int w2, const int *s2, const int *p2, char *str) {
    static const int px[3] = {1, 0, 1}, pz[3] = {0, 1, 1};
    unsigned char x[256], z[256];
    memset(x, 0, sizeof x); memset(z, 0, sizeof z);
    for (int i = 0; i < w1; i++) { x[s1[i]] ^= px[p1[i]]; z[s1[i]] ^= pz[p1[i]]; }
    for (int i = 0; i < w2; i++) { x[s2[i]] ^= px[p2[i]]; z[s2[i]] ^= pz[p2[i]]; }
    int w = 0;
    for (int q = 0; q < n; q++) { if (x[q] | z[q]) w++; if (str) str[q] = "IZXY"[x[q] * 2 + z[q]]; }
    if (str) str[n] = 0;
    return w;
}
static int best_w = 1000;
static char best_str[300];
static uint64_t n_harm = 0;
static void found(int w1, const int *s1, const int *p1, uint64_t rep) {
    int s2[MAXA], p2[MAXA];
    int w2 = unpack(rep, s2, p2);
    char str[300];
    int w = sumweight(w1, s1, p1, w2, s2, p2, str);
#pragma omp critical
    { n_harm++; if (w < best_w) { best_w = w; strcpy(best_str, str); } }
}
static slot_t *alloc_table(uint64_t c) {
    void *p = NULL;
    size_t bytes = (size_t)c * sizeof(slot_t);
    if (posix_memalign(&p, 1 << 21, bytes)) return NULL;
    madvise(p, bytes, MADV_HUGEPAGE);
    slot_t *t = (slot_t *)p;
    for (uint64_t i = 0; i < c; i++) t[i].rep = EMPTY;
    return t;
}
static void grow(void) {
    uint64_t nc = cap * 2, nm = nc - 1;
    slot_t *nt = alloc_table(nc);
    if (!nt) { fprintf(stderr, "no memory to grow table to %llu\n", (unsigned long long)nc); exit(4); }
    for (uint64_t i = 0; i < cap; i++) {
        if (T[i].rep == EMPTY) continue;
        uint64_t h = hsh(T[i].key) & nm;
        while (nt[h].rep != EMPTY) h = (h + 1) & nm;
        nt[h] = T[i];
    }
    free(T); T = nt; cap = nc; mask = nm;
}
static uint64_t ins_count = 0, dupes = 0;
static void insert(int w, const int *site, const int *pa) {
    uint64_t s[W1];
    synbits(w, site, pa, s);
    ins_count++;
    uint64_t h = hsh(s) & mask;
    for (;;) {
        if (T[h].rep == EMPTY) {
            for (int j = 0; j < W1; j++) T[h].key[j] = s[j];
            T[h].rep = pack(w, site, pa);
            used++;
            if (used * 4 > cap * 3) grow();
            return;
        }
        if (keyeq(T[h].key, s)) {
            dupes++;
            int s2[MAXA], p2[MAXA];
            int w2 = unpack(T[h].rep, s2, p2);
            uint64_t l1[MAXW2], l2[MAXW2];
            logbits(w, site, pa, l1); logbits(w2, s2, p2, l2);
            int diff = 0;
            for (int j = 0; j < W2; j++) diff |= (l1[j] != l2[j]);
            if (diff) found(w, site, pa, T[h].rep);
            return;
        }
        h = (h + 1) & mask;
    }
}
/* insert every error of weight <= b whose lowest site is j */
static void insert_lowest(int j, int b, int depth, int start, int *site, int *pa) {
    if (depth > 0) insert(depth, site, pa);
    if (depth == b) return;
    if (depth == 0) {
        site[0] = j;
        for (int p = 0; p < 3; p++) { pa[0] = p; insert_lowest(j, b, 1, j + 1, site, pa); }
        return;
    }
    for (int q = start; q < n; q++) {
        site[depth] = q;
        for (int p = 0; p < 3; p++) { pa[depth] = p; insert_lowest(j, b, depth + 1, q + 1, site, pa); }
    }
}
static inline uint64_t lookup(const uint64_t *s) {
    uint64_t h = hsh(s) & mask;
    for (;;) {
        uint64_t v = T[h].rep;
        if (v == EMPTY) return EMPTY;
        if (keyeq(T[h].key, s)) return v;
        h = (h + 1) & mask;
    }
}
static void check_hit(int w1, const int *site, const int *pa, uint64_t rep) {
    int s2[MAXA], p2[MAXA];
    int w2 = unpack(rep, s2, p2);
    uint64_t l1[MAXW2], l2[MAXW2];
    logbits(w1, site, pa, l1); logbits(w2, s2, p2, l2);
    int diff = 0;
    for (int j = 0; j < W2; j++) diff |= (l1[j] != l2[j]);
    if (diff) found(w1, site, pa, rep);
}
/* sites site[0..depth-1] fixed, syndrome pre; fill sites depth..a-1 from [start, end) increasing */
static uint64_t rec(int depth, int a, int start, int end, int *site, int *pa, const uint64_t *pre) {
    if (depth == a) {
        uint64_t v = lookup(pre);
        if (v != EMPTY) check_hit(a, site, pa, v);
        return 1;
    }
    uint64_t cnt = 0;
    if (depth == a - 1) {
        uint64_t bs[768][W1], bh[768];
        int m = 0;
        for (int q = start; q < end; q++) for (int p = 0; p < 3; p++) {
            const uint64_t *c = SYN + (uint64_t)(q * 3 + p) * W1;
            for (int t = 0; t < W1; t++) bs[m][t] = pre[t] ^ c[t];
            bh[m] = hsh(bs[m]) & mask;
            __builtin_prefetch(&T[bh[m]]);
            m++;
        }
        for (int c2 = 0; c2 < m; c2++) {
            uint64_t h = bh[c2], v;
            for (;;) { v = T[h].rep; if (v == EMPTY) break; if (keyeq(T[h].key, bs[c2])) break; h = (h + 1) & mask; }
            if (v != EMPTY) { site[depth] = start + c2 / 3; pa[depth] = c2 % 3; check_hit(a, site, pa, v); }
        }
        return (uint64_t)m;
    }
    for (int q = start; q < end; q++) for (int p = 0; p < 3; p++) {
        uint64_t nx[W1];
        const uint64_t *c = SYN + (uint64_t)(q * 3 + p) * W1;
        for (int t = 0; t < W1; t++) nx[t] = pre[t] ^ c[t];
        site[depth] = q; pa[depth] = p;
        cnt += rec(depth + 1, a, q + 1, end, site, pa, nx);
    }
    return cnt;
}
/* all errors of weight a whose highest site is j (site[0] = j, the others below j) */
static uint64_t phase(int j, int a) {
    uint64_t total = 0;
    if (a == 1) {
        for (int p = 0; p < 3; p++) { int site[1] = {j}, pa[1] = {p}; uint64_t v = lookup(SYN + (uint64_t)(j * 3 + p) * W1); if (v != EMPTY) check_hit(1, site, pa, v); total++; }
        return total;
    }
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total)
    for (int s1 = 0; s1 < j; s1++) {
        int site[MAXA], pa[MAXA];
        for (int pj = 0; pj < 3; pj++) for (int p1 = 0; p1 < 3; p1++) {
            uint64_t pre[W1];
            for (int t = 0; t < W1; t++) pre[t] = SYN[(uint64_t)(j * 3 + pj) * W1 + t] ^ SYN[(uint64_t)(s1 * 3 + p1) * W1 + t];
            site[0] = j; pa[0] = pj; site[1] = s1; pa[1] = p1;
            total += rec(2, a, s1 + 1, j, site, pa, pre);
        }
    }
    return total;
}
/* all errors of weight exactly w, looked up in the (full) table */
static uint64_t all_weight(int w) {
    uint64_t total = 0;
    if (w == 0) { int site[1], pa[1]; uint64_t s[W1] = {0}; uint64_t v = lookup(s); if (v != EMPTY) check_hit(0, site, pa, v); return 1; }
    if (w == 1) {
        for (int q = 0; q < n; q++) for (int p = 0; p < 3; p++) { int site[1] = {q}, pa[1] = {p}; uint64_t v = lookup(SYN + (uint64_t)(q * 3 + p) * W1); if (v != EMPTY) check_hit(1, site, pa, v); total++; }
        return total;
    }
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total)
    for (int s0 = 0; s0 < n; s0++) {
        int site[MAXA], pa[MAXA];
        for (int p0 = 0; p0 < 3; p0++) {
            site[0] = s0; pa[0] = p0;
            total += rec(1, w, s0 + 1, n, site, pa, SYN + (uint64_t)(s0 * 3 + p0) * W1);
        }
    }
    return total;
}
static double binom(int a, int b) { double v = 1; for (int i = 0; i < b; i++) v = v * (a - i) / (i + 1); return v; }
static double p3(int w) { double v = 1; for (int i = 0; i < w; i++) v *= 3; return v; }

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: mitmg tables.bin a b [threads]\n"); return 2; }
    FILE *f = fopen(argv[1], "rb");
    if (!f) { perror("open"); return 2; }
    int hdr[4];
    if (fread(hdr, 4, 4, f) != 4) return 2;
    n = hdr[0]; r = hdr[1]; L = hdr[2];
    W2 = L ? (L + 63) / 64 : 1;
    int fileW1 = (r + 63) / 64; if (fileW1 < 1) fileW1 = 1;
    if (fileW1 > W1 || W2 > MAXW2 || n > 256) { fprintf(stderr, "sizes not supported (r=%d L=%d n=%d)\n", r, L, n); return 3; }
    SYN = calloc((size_t)n * 3 * W1, 8); LOG = calloc((size_t)n * 3 * W2, 8);
    for (int q = 0; q < n * 3; q++) {
        if (fread(SYN + (uint64_t)q * W1, 8, fileW1, f) != (size_t)fileW1) return 2;
        if (fread(LOG + (uint64_t)q * W2, 8, W2, f) != (size_t)W2) return 2;
    }
    fclose(f);
    int a = atoi(argv[2]), b = atoi(argv[3]);
    if (a < 1 || a > 7 || b < 0 || b > 5) return 3;
#ifdef _OPENMP
    omp_set_num_threads(argc > 4 ? atoi(argv[4]) : 4);
#endif
    time_t t0 = time(NULL);
    cap = 1 << 16; mask = cap - 1; used = 0;
    T = alloc_table(cap);
    int site[MAXA], pa[MAXA];
    insert(0, site, pa);                       /* identity */
    uint64_t qa = 0;
    for (int j = n - 1; j >= 0; j--) {
        if (j >= a - 1) qa += phase(j, a);
        insert_lowest(j, b, 0, 0, site, pa);
    }
    double want_ins = 0; for (int w = 0; w <= b; w++) want_ins += binom(n, w) * p3(w);
    double want_a = binom(n, a) * p3(a);
    if ((double)ins_count != want_ins || (double)qa != want_a) {
        fprintf(stderr, "count mismatch: inserted %llu want %.0f; weight-%d looked up %llu want %.0f\n",
                (unsigned long long)ins_count, want_ins, a, (unsigned long long)qa, want_a);
        return 5;
    }
    printf("TABLE n=%d r=%d L=%d b=%d errors=%llu syndromes=%llu same_syndrome=%llu cap=%llu weight%d_lookups=%llu %lds\n", n, r, L, b,
           (unsigned long long)ins_count, (unsigned long long)used, (unsigned long long)dupes, (unsigned long long)cap, a,
           (unsigned long long)qa, (long)(time(NULL) - t0));
    fflush(stdout);
    double want_low = 0; uint64_t got_low = 0;
    for (int w = 0; w < a; w++) { want_low += binom(n, w) * p3(w); got_low += all_weight(w); }
    if ((double)got_low != want_low) { fprintf(stderr, "count mismatch (low weights) %llu %.0f\n", (unsigned long long)got_low, want_low); return 5; }
    if (n_harm == 0)
        printf("RESULT n=%d k=%d a=%d b=%d no_harmful_upto=%d distance_at_least=%d seconds=%ld\n", n, n - r, a, b, a + b, a + b + 1, (long)(time(NULL) - t0));
    else
        printf("RESULT n=%d k=%d a=%d b=%d HARMFUL_FOUND count=%llu min_weight_seen=%d seconds=%ld\nSTRING %s\n", n, n - r, a, b,
               (unsigned long long)n_harm, best_w, (long)(time(NULL) - t0), best_str);
    return 0;
}

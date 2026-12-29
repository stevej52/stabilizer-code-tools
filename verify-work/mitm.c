/* mitm.c: prove that a qubit stabilizer code has no harmful string of weight <= a + b (meet in the middle on
 * syndromes), or find a harmful string of a given weight (random search).  Written 28 Dec 2026 for VERIFY-ALL.
 *
 *   mitm <tables.bin> prove a b [threads]
 *   mitm <tables.bin> witness a b target samples seed [threads]
 *
 * tables.bin (from prep.py): n, r, L; for each site q and error P in X, Z, Y: r syndrome bits, L logical bits.
 * An error e is harmful when its syndrome is 0 and its logical bits are not 0 (it commutes with every check and
 * is not in the check group).
 *
 * prove: every error e2 of weight <= b is put in a table keyed by its syndrome, one representative per syndrome.
 * When a second error has the same syndrome, their logical bits are compared: if they differ, the sum is harmful
 * (weight <= 2b).  Then every error e1 of weight <= a is looked up.  A harmful e of weight w <= a + b splits as
 * e1 = its first min(w, a) sites and e2 = the rest (weight <= b), with equal syndromes; e1 + rep(syndrome) is then
 * harmful too (rep + e2 is in the check group), so it is caught.  No catch at all = no harmful string of weight
 * <= a + b, so the distance is at least a + b + 1.  Counts of errors tried are printed and checked.
 * witness: random errors e1 of weight a are looked up; a catch whose sum has exactly the target weight is printed.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef W1
#define W1 1
#endif
#define MAXW2 8
#define MAXA 12

static int n, r, L, W2;
static uint64_t *SYN;   /* [n*3][W1] */
static uint64_t *LOG;   /* [n*3][W2] */

/* table */
static uint64_t cap, mask;
static uint64_t *KEY;   /* [cap][W1] */
static uint64_t *REP;   /* [cap], EMPTY if free; packed error: up to 6 (site 8 bits, pauli 2 bits) + weight 4 bits */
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
/* weight and string of the sum of two errors */
static int sumweight(int w1, const int *s1, const int *p1, int w2, const int *s2, const int *p2, char *str) {
    static const int px[3] = {1, 0, 1}, pz[3] = {0, 1, 1};
    unsigned char x[256], z[256];
    memset(x, 0, sizeof x); memset(z, 0, sizeof z);
    for (int i = 0; i < w1; i++) { x[s1[i]] ^= px[p1[i]]; z[s1[i]] ^= pz[p1[i]]; }
    for (int i = 0; i < w2; i++) { x[s2[i]] ^= px[p2[i]]; z[s2[i]] ^= pz[p2[i]]; }
    int w = 0;
    for (int q = 0; q < n; q++) {
        if (x[q] | z[q]) w++;
        if (str) str[q] = "IZXY"[x[q] * 2 + z[q]];
    }
    if (str) str[n] = 0;
    return w;
}

/* found harmful strings */
static int best_w = 1000;
static char best_str[300];
static uint64_t n_harm = 0;
static void found(int w1, const int *s1, const int *p1, uint64_t rep) {
    int s2[MAXA], p2[MAXA];
    int w2 = unpack(rep, s2, p2);
    char str[300];
    int w = sumweight(w1, s1, p1, w2, s2, p2, str);
#pragma omp critical
    {
        n_harm++;
        if (w < best_w) { best_w = w; strcpy(best_str, str); }
    }
}

static uint64_t build_entries = 0, build_dupes = 0;
static void insert(int w, const int *site, const int *pa) {
    uint64_t s[W1];
    synbits(w, site, pa, s);
    uint64_t h = hsh(s) & mask;
    for (;;) {
        if (REP[h] == EMPTY) {
            for (int j = 0; j < W1; j++) KEY[h * W1 + j] = s[j];
            REP[h] = pack(w, site, pa);
            build_entries++;
            return;
        }
        if (keyeq(KEY + h * W1, s)) {
            build_dupes++;
            int s2[MAXA], p2[MAXA];
            int w2 = unpack(REP[h], s2, p2);
            uint64_t l1[MAXW2], l2[MAXW2];
            logbits(w, site, pa, l1); logbits(w2, s2, p2, l2);
            int diff = 0;
            for (int j = 0; j < W2; j++) diff |= (l1[j] != l2[j]);
            if (diff) found(w, site, pa, REP[h]);
            return;
        }
        h = (h + 1) & mask;
    }
}
/* all errors of weight w (sites increasing), recursive */
static uint64_t enum_count;
static void build_rec(int depth, int w, int start, int *site, int *pa) {
    if (depth == w) { insert(w, site, pa); enum_count++; return; }
    for (int q = start; q < n; q++) {
        site[depth] = q;
        for (int p = 0; p < 3; p++) { pa[depth] = p; build_rec(depth + 1, w, q + 1, site, pa); }
    }
}

static inline uint64_t lookup(const uint64_t *s) {
    uint64_t h = hsh(s) & mask;
    for (;;) {
        uint64_t v = REP[h];
        if (v == EMPTY) return EMPTY;
        if (keyeq(KEY + h * W1, s)) return v;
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

/* query: errors of weight exactly w; the first two sites are split over threads */
static uint64_t query_weight(int w) {
    uint64_t total = 0;
    if (w == 0) {
        int site[1], pa[1]; uint64_t s[W1]; synbits(0, site, pa, s);
        uint64_t v = lookup(s); if (v != EMPTY) check_hit(0, site, pa, v);
        return 1;
    }
    if (w == 1) {
        for (int q = 0; q < n; q++) for (int p = 0; p < 3; p++) {
            int site[1] = {q}, pa[1] = {p}; uint64_t s[W1]; synbits(1, site, pa, s);
            uint64_t v = lookup(s); if (v != EMPTY) check_hit(1, site, pa, v); total++;
        }
        return total;
    }
    long long npairs = (long long)n * n;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total)
    for (long long ij = 0; ij < npairs; ij++) {
        int i = (int)(ij / n), j = (int)(ij % n);
        if (j <= i) continue;
        int site[MAXA], pa[MAXA];
        uint64_t pre[MAXA + 1][W1];
        uint64_t loc = 0;
        site[0] = i; site[1] = j;
        for (int p0 = 0; p0 < 3; p0++) for (int p1 = 0; p1 < 3; p1++) {
            pa[0] = p0; pa[1] = p1;
            for (int t = 0; t < W1; t++) pre[2][t] = SYN[(uint64_t)(i * 3 + p0) * W1 + t] ^ SYN[(uint64_t)(j * 3 + p1) * W1 + t];
            if (w == 2) {
                uint64_t v = lookup(pre[2]); if (v != EMPTY) check_hit(2, site, pa, v); loc++;
                continue;
            }
            /* depth 2.. w-1 by an explicit stack */
            int d = 2;
            int pos[MAXA]; int pp[MAXA];
            pos[2] = j + 1; pp[2] = 0;
            while (d >= 2) {
                if (pos[d] >= n) { d--; if (d >= 2) { pp[d]++; if (pp[d] == 3) { pp[d] = 0; pos[d]++; } } continue; }
                if (d == w - 1) {
                    /* last site: the whole remaining range at once, table lines fetched ahead */
                    uint64_t bs[768][W1]; uint64_t bh[768];
                    int cnt = 0;
                    for (int l = pos[d]; l < n; l++) for (int p = 0; p < 3; p++) {
                        const uint64_t *c = SYN + (uint64_t)(l * 3 + p) * W1;
                        for (int t = 0; t < W1; t++) bs[cnt][t] = pre[d][t] ^ c[t];
                        uint64_t h = hsh(bs[cnt]) & mask; bh[cnt] = h;
                        __builtin_prefetch(&REP[h]); __builtin_prefetch(&KEY[h * W1]);
                        cnt++;
                    }
                    for (int c2 = 0; c2 < cnt; c2++) {
                        uint64_t h = bh[c2], v;
                        for (;;) {
                            v = REP[h];
                            if (v == EMPTY) break;
                            if (keyeq(KEY + h * W1, bs[c2])) break;
                            h = (h + 1) & mask;
                        }
                        if (v != EMPTY) { site[d] = pos[d] + c2 / 3; pa[d] = c2 % 3; check_hit(w, site, pa, v); }
                    }
                    loc += cnt;
                    pos[d] = n;
                    continue;
                }
                site[d] = pos[d]; pa[d] = pp[d];
                const uint64_t *c = SYN + (uint64_t)(pos[d] * 3 + pp[d]) * W1;
                for (int t = 0; t < W1; t++) pre[d + 1][t] = pre[d][t] ^ c[t];
                if (d == w - 1) {
                    uint64_t v = lookup(pre[d + 1]);
                    if (v != EMPTY) check_hit(w, site, pa, v);
                    loc++;
                    pp[d]++; if (pp[d] == 3) { pp[d] = 0; pos[d]++; }
                } else {
                    d++; pos[d] = pos[d - 1] + 1; pp[d] = 0;
                }
            }
        }
        total += loc;
    }
    return total;
}

static double binom(int a, int b) { double v = 1; for (int i = 0; i < b; i++) v = v * (a - i) / (i + 1); return v; }
static double p3(int w) { double v = 1; for (int i = 0; i < w; i++) v *= 3; return v; }

static uint64_t rng_next(uint64_t *s) { uint64_t x = *s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; *s = x; return x; }

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: mitm tables.bin prove a b [threads] | witness a b target samples seed [threads]\n"); return 2; }
    FILE *f = fopen(argv[1], "rb");
    if (!f) { perror("open"); return 2; }
    int hdr[4];
    if (fread(hdr, 4, 4, f) != 4) return 2;
    n = hdr[0]; r = hdr[1]; L = hdr[2];
    W2 = L ? (L + 63) / 64 : 1;
    int fileW1 = (r + 63) / 64; if (fileW1 < 1) fileW1 = 1;
    if (fileW1 > W1) { fprintf(stderr, "r=%d needs W1=%d\n", r, fileW1); return 3; }
    if (W2 > MAXW2 || n > 256) { fprintf(stderr, "too large\n"); return 3; }
    SYN = calloc((size_t)n * 3 * W1, 8); LOG = calloc((size_t)n * 3 * W2, 8);
    for (int q = 0; q < n * 3; q++) {
        if (fread(SYN + (uint64_t)q * W1, 8, fileW1, f) != (size_t)fileW1) return 2;
        if (fread(LOG + (uint64_t)q * W2, 8, W2, f) != (size_t)W2) return 2;
    }
    fclose(f);
    const char *mode = argv[2];
    int a = atoi(argv[3]), b = atoi(argv[4]);
    int witness = !strcmp(mode, "witness");
    if (a > MAXA || b > 6 || a < 0 || b < 0 || (!witness && a > 6)) return 3;
    int threads = 4;
    if (!witness && argc > 5) threads = atoi(argv[5]);
    if (witness && argc > 8) threads = atoi(argv[8]);
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    double want_b = 0; for (int w = 0; w <= b; w++) want_b += binom(n, w) * p3(w);
    cap = 1024; while ((double)cap < want_b * 1.6) cap <<= 1;
    mask = cap - 1;
    KEY = malloc((size_t)cap * W1 * 8); REP = malloc((size_t)cap * 8);
    if (!KEY || !REP) { fprintf(stderr, "no memory for table of %llu\n", (unsigned long long)cap); return 4; }
    memset(REP, 0xFF, (size_t)cap * 8);
    time_t t0 = time(NULL);
    int site[MAXA], pa[MAXA];
    enum_count = 0;
    for (int w = 0; w <= b; w++) build_rec(0, w, 0, site, pa);
    if ((double)enum_count != want_b) { fprintf(stderr, "build count %llu != %.0f\n", (unsigned long long)enum_count, want_b); return 5; }
    int build_best = best_w; uint64_t build_harm = n_harm;
    printf("TABLE n=%d r=%d L=%d b=%d errors=%llu syndromes=%llu same_syndrome=%llu harmful_in_table=%llu cap=%llu\n", n, r, L, b,
           (unsigned long long)enum_count, (unsigned long long)build_entries, (unsigned long long)build_dupes,
           (unsigned long long)build_harm, (unsigned long long)cap);
    fflush(stdout);
    if (!witness) {
        double want_a = 0; uint64_t got = 0;
        for (int w = 0; w <= a; w++) {
            want_a += binom(n, w) * p3(w);
            got += query_weight(w);
            printf("QUERIED weight %d: total %llu, harmful so far %llu, %lds\n", w, (unsigned long long)got, (unsigned long long)n_harm, (long)(time(NULL) - t0));
            fflush(stdout);
        }
        if ((double)got != want_a) { fprintf(stderr, "query count %llu != %.0f\n", (unsigned long long)got, want_a); return 5; }
        if (n_harm == 0)
            printf("RESULT n=%d k=%d a=%d b=%d no_harmful_upto=%d distance_at_least=%d seconds=%ld\n", n, n - r, a, b, a + b, a + b + 1, (long)(time(NULL) - t0));
        else
            printf("RESULT n=%d k=%d a=%d b=%d HARMFUL_FOUND count=%llu min_weight_seen=%d table_min=%d seconds=%ld\nSTRING %s\n", n, n - r, a, b,
                   (unsigned long long)n_harm, best_w, build_harm ? build_best : -1, (long)(time(NULL) - t0), best_str);
        return 0;
    }
    /* witness search */
    int target = atoi(argv[5]);
    long long samples = atoll(argv[6]);
    uint64_t seed = strtoull(argv[7], 0, 10) * 0x9E3779B97F4A7C15ULL + 12345;
    volatile int stop = 0;
    char wit[300] = {0}; int witw = 0; long long tried = 0; char light[300] = {0}; int lightw = 1000;
#pragma omp parallel reduction(+ : tried)
    {
        uint64_t st = seed;
#ifdef _OPENMP
        st ^= (uint64_t)(omp_get_thread_num() + 1) * 0xD1B54A32D192ED03ULL;
#endif
        for (int i = 0; i < 20; i++) rng_next(&st);
        int s1[MAXA], p1[MAXA];
        for (long long t = 0; t < samples && !stop; t++) {
            for (int i = 0; i < a; i++) {
                int ok;
                do { s1[i] = (int)(rng_next(&st) % (uint64_t)n); ok = 1; for (int j = 0; j < i; j++) if (s1[j] == s1[i]) ok = 0; } while (!ok);
                p1[i] = (int)(rng_next(&st) % 3);
            }
            tried++;
            uint64_t s[W1]; synbits(a, s1, p1, s);
            uint64_t v = lookup(s);
            if (v == EMPTY) continue;
            int s2[MAXA], p2[MAXA]; int w2 = unpack(v, s2, p2);
            uint64_t l1[MAXW2], l2[MAXW2]; logbits(a, s1, p1, l1); logbits(w2, s2, p2, l2);
            int diff = 0; for (int j = 0; j < W2; j++) diff |= (l1[j] != l2[j]);
            if (!diff) continue;
            char str[300]; int w = sumweight(a, s1, p1, w2, s2, p2, str);
#pragma omp critical
            {
                if (w == target && !witw) { witw = w; strcpy(wit, str); stop = 1; }
                if (w < target && w < lightw) { lightw = w; strcpy(light, str); stop = 1; }
            }
        }
    }
    if (lightw < 1000) printf("LIGHTER weight=%d STRING %s\n", lightw, light);
    if (witw) printf("WITNESS weight=%d tried=%lld seconds=%ld\nSTRING %s\n", witw, tried, (long)(time(NULL) - t0), wit);
    else printf("NO_WITNESS tried=%lld seconds=%ld\n", tried, (long)(time(NULL) - t0));
    return 0;
}

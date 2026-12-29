// weights_kernel.cl : weight count of a stabilizer group on a graphics card (OpenCL 1.2).
// Written 2026-12-26 for gpu_weights.py (same folder).  Public mathematics only.
//
// The r independent check rows are split by the host program into three sets:
//   inner (B rows)  : walked inside each thread in Gray-code order (each step multiplies by ONE row)
//   mid   (m rows)  : all 2^m products are in a table on the card; thread number t starts from table entry t
//   high  (the rest): one product per kernel call, handed in as "base"
// so one kernel call counts 2^(m+B) group elements:  base * mid[t] * (every product of the inner rows).
// A row is 2*W words of 32 bits: the x bits (W words) and then the z bits (W words); site i is bit i%32 of word i/32.
// The weight of an element is the number of sites where x or z is set: popcount(x | z).
//
// Counting: every thread has its own private slice of NB counters in the work-group's local memory, so no two
// threads ever write the same counter.
//   HIST_LOCAL8  : one-byte counters.  When a byte counter wraps from 255 to 0 the thread adds 256 to the shared
//                  total at once; what is left in the bytes is added at the end of the call.  Nothing is lost: every
//                  wrap is paid in the same statement that causes it.
//   HIST_LOCAL16 : 16-bit counters; a thread counts at most 2^15 elements per call (the host refuses B > 15), so
//                  they cannot wrap; they are added to the shared total at the end of the call.
// The shared total ("ghist", NB words of 32 bits) is only touched with atomic_add.  It wraps modulo 2^32; the host
// reads it after every call (a call counts fewer than 2^32 elements) and takes the difference modulo 2^32, which is
// then exact, and checks that the differences add up to the number of elements of the call.
//
// Build options:  -D W=1..8  -D NB=n+1  -D B=inner rows (0..)  -D C=rows kept in registers (0..4, C<=B)
//                 and one of  -D HIST_LOCAL8  or  -D HIST_LOCAL16

#if W == 1
#define FOREACH(M) M(0)
#elif W == 2
#define FOREACH(M) M(0) M(1)
#elif W == 3
#define FOREACH(M) M(0) M(1) M(2)
#elif W == 4
#define FOREACH(M) M(0) M(1) M(2) M(3)
#elif W == 5
#define FOREACH(M) M(0) M(1) M(2) M(3) M(4)
#elif W == 6
#define FOREACH(M) M(0) M(1) M(2) M(3) M(4) M(5)
#elif W == 7
#define FOREACH(M) M(0) M(1) M(2) M(3) M(4) M(5) M(6)
#elif W == 8
#define FOREACH(M) M(0) M(1) M(2) M(3) M(4) M(5) M(6) M(7)
#else
#error W must be 1..8
#endif
#if C < 0 || C > 4 || C > B
#error C must be 0..4 and at most B
#endif
#if defined(HIST_LOCAL8) == defined(HIST_LOCAL16)
#error give exactly one of HIST_LOCAL8 and HIST_LOCAL16
#endif
#if defined(HIST_LOCAL16) && B > 15
#error with 16-bit counters B must be at most 15
#endif

#define DECL(i)   uint x##i, z##i;
#define START(i)  x##i = bp[i] ^ mp[i]; z##i = bp[W + i] ^ mp[W + i];
#define XORP(i)   x##i ^= gp[i]; z##i ^= gp[W + i];
#define POPC(i)   + popcount(x##i | z##i)
#define WEIGHT    (0u FOREACH(POPC))

#define LOADG0(i) const uint a0x##i = lowg[i],         a0z##i = lowg[W + i];
#define LOADG1(i) const uint a1x##i = lowg[2 * W + i], a1z##i = lowg[3 * W + i];
#define LOADG2(i) const uint a2x##i = lowg[4 * W + i], a2z##i = lowg[5 * W + i];
#define LOADG3(i) const uint a3x##i = lowg[6 * W + i], a3z##i = lowg[7 * W + i];
#define XG0(i)    x##i ^= a0x##i; z##i ^= a0z##i;
#define XG1(i)    x##i ^= a1x##i; z##i ^= a1z##i;
#define XG2(i)    x##i ^= a2x##i; z##i ^= a2z##i;
#define XG3(i)    x##i ^= a3x##i; z##i ^= a3z##i;

#if defined(HIST_LOCAL8)
typedef uchar cnt_t;
#define COUNT { const uint w_ = WEIGHT; const uchar c_ = (uchar)(h[w_] + (uchar)1); h[w_] = c_; \
                if (c_ == 0) atomic_add(&ghist[w_], 256u); }
#else
typedef ushort cnt_t;
#define COUNT { h[WEIGHT]++; }
#endif

// position of the lowest set bit of v (v not 0)
#define LOWBIT(v) (31u - clz((v) & (0u - (v))))

__kernel void count(__global const uint *mid,      // 2^m table entries, 2*W words each
                    __global const uint *lowg,     // the B inner rows, 2*W words each (at least one row is present)
                    __global const uint *bases,    // one base element per call, 2*W words each
                    const uint call,               // which base to use
                    __global volatile uint *ghist, // shared totals, NB words
                    __local cnt_t *lh)             // local size * NB counters
{
    const size_t gid = get_global_id(0);
    const __global uint *bp = bases + (size_t)call * (2 * W);
    const __global uint *mp = mid + gid * (2 * W);
    FOREACH(DECL)
    FOREACH(START)

    __local cnt_t *h = lh + get_local_id(0) * NB;
    for (uint w = 0; w < NB; w++) h[w] = 0;

#if C >= 1
    FOREACH(LOADG0)
#endif
#if C >= 2
    FOREACH(LOADG1)
#endif
#if C >= 3
    FOREACH(LOADG2)
#endif
#if C >= 4
    FOREACH(LOADG3)
#endif

    // Gray code over the B inner rows: step g (1 .. 2^B - 1) multiplies by row LOWBIT(g).
    // The first C rows sit in registers and their steps are written out; the others are fetched from "lowg".
    const uint outer_n = 1u << (B - C);
    for (uint o = 0; o < outer_n; o++) {
        if (o) {
            const __global uint *gp = lowg + (size_t)(C + LOWBIT(o)) * (2 * W);
            FOREACH(XORP)
        }
        COUNT
#if C == 1
        FOREACH(XG0) COUNT
#elif C == 2
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT
#elif C == 3
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT FOREACH(XG2) COUNT
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT
#elif C == 4
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT FOREACH(XG2) COUNT
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT FOREACH(XG3) COUNT
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT FOREACH(XG2) COUNT
        FOREACH(XG0) COUNT FOREACH(XG1) COUNT FOREACH(XG0) COUNT
#endif
    }

    for (uint w = 0; w < NB; w++) {
        const uint v = h[w];
        if (v) atomic_add(&ghist[w], v);
    }
}

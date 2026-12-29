"""The nine cases of PA-NEW-C1 RESULT.md section 4, recomputed independently with yz_bound.py.
For each case: U under Codex's mode A and mode B formulas at Codex's L (exact Fraction, compared with
Codex's term-by-term rounded-up integer), then the exact version X at its best L, and for each (n,d)
the largest k that each version reaches, next to the plain quantum GV bound."""
import sys, os, time
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y

CASES = [  # (label, n, k, d, L, mode, Codex scaled value)
    ('Y1', 122, 58, 12, 122, 'A', 226670628148283212),
    ('Y2', 125, 61, 12, 125, 'A', 292173410957301637),
    ('Y3', 169, 95, 13, 169, 'A', 258039197161811655),
    ('Y4', 170, 96, 13, 170, 'A', 275969795856174498),
    ('Y5', 171, 97, 13, 171, 'A', 295026060946822311),
    ('Y6', 121, 58, 12, 121, 'B', 416237391487738244),
    ('Y7', 125, 62, 12, 84, 'B', 888704172841049709),
    ('Y8', 169, 96, 13, 169, 'B', 516132198642948444),
    ('Y9', 170, 97, 13, 170, 'B', 574062873144476490),
]
E18 = 10 ** 18

def gv_plain_maxk(n, d):
    """Largest k with (V-1)(2^{n+k}-1)/(2^{2n}-1) < 1: random isotropic (n-k)-space, union bound."""
    V = sum(Y.comb(n, i) * 3 ** i for i in range(d))
    best = None
    for k in range(0, n):
        if (V - 1) * (2 ** (n + k) - 1) < 2 ** (2 * n) - 1:
            best = k
    return best

def main():
    ctxs = {}
    t0 = time.time()
    for (n, d) in sorted({(c[1], c[3]) for c in CASES}):
        ctxs[(n, d)] = Y.Ctx(n, d, n)
        print('context n=%d d=%d built (V=%d, %.1fs)' % (n, d, ctxs[(n, d)].V, time.time() - t0), flush=True)
    print()
    print('case   n   k  d    L mode  Codex(1e18, rounded up)   mine exact x1e18 (same formulas)    agree?   X: U at best L')
    for (lab, n, k, d, L, mode, cx) in CASES:
        ctx = ctxs[(n, d)]
        P1, EZ, tl = Y.terms(ctx, k, mode)
        u = Y.U_of_L(P1, EZ, tl, L)
        mine = u * E18
        # Codex rounds each of 2 + 2(L-2) terms up: so cx - (2L) <= mine <= cx
        ok = (cx - 2 * L <= mine <= cx)
        P1x, EZx, tlx = Y.terms(ctx, k, 'X')
        ux, Lx = Y.best_L(P1x, EZx, tlx)
        print('%s  %3d %3d %2d  %3d  %s   %20d   %24.3f   %s   %.6f (L=%d)' % (lab, n, k, d, L, mode, cx, float(mine), 'yes' if ok else 'NO', float(ux), Lx))
    print()
    print('largest k reached (U < 1) at each (n,d), each version at its own best L; plain GV for comparison')
    for (n, d) in sorted(ctxs):
        ctx = ctxs[(n, d)]
        res = {}
        g = gv_plain_maxk(n, d)
        for mode in ('A', 'B', 'X'):
            kk = None
            for k in range(g, g + 20):   # U grows with k; stop at the first k that fails
                P1, EZ, tl = Y.terms(ctx, k, mode)
                u, L = Y.best_L(P1, EZ, tl)
                if u < 1:
                    kk = (k, round(float(u), 4), L)
                else:
                    break
            res[mode] = kk
        print('n=%d d=%d  plainGV k<=%s   A: %s   B: %s   X: %s' % (n, d, gv_plain_maxk(n, d), res['A'], res['B'], res['X']), flush=True)
    print('total %.1fs' % (time.time() - t0))

if __name__ == '__main__':
    main()

"""Check that Codex's mode-B count T_t is at least 2^t times the exact number P_t of t-tuples in B^t whose
sum is symplectically orthogonal to every member (P_t exact from yz_bound.Ctx, itself brute-force checked
on tiny sizes in test_small.py).  Also reports how loose T_t is."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y

def TB(ctx, t):
    V = ctx.V
    h = (t + 1) // 2
    bsum = sum(cw * abs(fw) ** h for cw, fw in zip(ctx.c, ctx.F))
    return min((2 * V) ** t, 2 * V ** t + (2 ** t - 2) * V ** (t - h - 1) * bsum)

for (n, d) in [(3, 2), (4, 2), (6, 3), (10, 3), (121, 12), (125, 12)]:
    ctx = Y.Ctx(n, d, n)
    worst = 0.0
    for t in range(3, n + 1):
        T = TB(ctx, t)
        assert 2 ** t * ctx.P[t] <= T, (n, d, t)
        worst = max(worst, (2 ** t * ctx.P[t]) / T)
    rows = []
    for t in (3, 5, 10, 20, 40, 80):
        if t <= n:
            rows.append('t=%d exact/(V^t)=%.3e  T_t/(2^t V^t)=%.3e' % (t, ctx.P[t] / ctx.V ** t, TB(ctx, t) / (2 ** t * ctx.V ** t)))
    print('n=%d d=%d: 2^t P_t <= T_t for all t<=n (max ratio %.3f)' % (n, d, worst))
    for r in rows: print('   ', r)

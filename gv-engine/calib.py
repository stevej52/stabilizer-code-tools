"""Calibration: where do (a) the plain quantum GV bound and (b) the finite Yuan-Zhu bound (Codex mode B
formulas, best L; cheap, no exact counts) give a pure [[n,k,>=d]] code with d above the table's lower bound?
Also checks every such claim against the table upper bound.  Usage: python -I -B calib.py n1 n2 ..."""
import csv, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y
T = {}
MAPCSV = os.environ.get('TABLE_CSV') or sys.exit('Set TABLE_CSV to a CSV with columns n, k, table_lower, table_upper '
                                              '(and optionally upper_used), e.g. MAP.csv of the map dataset.')
with open(MAPCSV, encoding='utf-8-sig', newline='') as f:
    for r in csv.DictReader(f):
        T[(int(r['n']), int(r['k']))] = (int(r['table_lower']), int(r.get('upper_used') or r['table_upper']))

def gvk(n, d):
    V = sum(Y.comb(n, i) * 3 ** i for i in range(d))
    ks = [k for k in range(0, n - 1) if (V - 1) * (2 ** (n + k) - 1) < 2 ** (2 * n) - 1]
    return max(ks) if ks else None

for n in [int(a) for a in sys.argv[1:]]:
    out = []
    for d in range(4, 40):
        g = gvk(n, d)
        if g is None: break
        ctx = Y.Ctx(n, d, n, need_exact_B=False)
        kb = None
        for k in range(g, n - 1):
            P1, EZ, tl = Y.terms(ctx, k, 'B')
            u, L = Y.best_L(P1, EZ, tl)
            if u < 1: kb = k
            else: break
        lo_g, up_g = T[(n, g)]
        row = 'd=%d GV k<=%d (table lower there %d, upper %d)' % (d, g, lo_g, up_g)
        if kb is not None:
            lo_b, up_b = T[(n, kb)]
            assert d <= up_b, ('ERROR above upper bound', n, kb, d)
            beyond = [k for k in range(g, kb + 1) if T[(n, k)][0] < d]
            row += ' | YZ-B k<=%d (table lower %d, upper %d); k values with table lower < d: %s' % (kb, lo_b, up_b, beyond)
        if lo_g < d: row += '  <-- plain GV beats table'
        out.append(row)
    print('n=%d' % n)
    for r in out: print('   ', r)
    sys.stdout.flush()

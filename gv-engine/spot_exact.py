"""Fully exact (Fraction) re-check of sample raised cells: U < 1 at the claimed (n,k,d) in the tight version 'XB'
and, where claimed, in mode 'A'; and U >= 1 one step further (d+1) for the tight version."""
import csv, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y
rows = list(csv.DictReader(open('TABLE-RAISE.csv', encoding='utf-8', newline='')))
pick = []
k1 = [r for r in rows if int(r['k']) >= 1]
two = sorted([r for r in k1 if int(r['raise_over_table']) == 2], key=lambda r: int(r['n']))
pick += two[:3]
pick += sorted(k1, key=lambda r: int(r['n']))[:2]                      # smallest n raised
pick += [r for r in k1 if r['n'] in ('200', '256') and int(r['raise_over_table']) == 2][:2]
t0 = time.time()
for r in pick:
    n, k, d = int(r['n']), int(r['k']), int(r['yz_tight_d'])
    ctx = Y.Ctx(n, d, n, need_exact_B=False)
    P1, EZ, tl = Y.terms(ctx, k, 'XB'); u, L = Y.best_L_all(P1, EZ, tl)
    s = 'n=%d k=%d tight d=%d: U_XB=%.6f (L=%d) %s' % (n, k, d, float(u), L, 'OK' if u < 1 else 'FAIL')
    dA = int(r['yz_modeA_d'])
    if dA > int(r['gv_d']):
        cA = Y.Ctx(n, dA, n, need_exact_B=False)
        P1, EZ, tl = Y.terms(cA, k, 'A'); uA, LA = Y.best_L_all(P1, EZ, tl)
        s += ' | mode A d=%d: U_A=%.6f %s' % (dA, float(uA), 'OK' if uA < 1 else 'FAIL')
    c2 = Y.Ctx(n, d + 1, n, need_exact_B=False)
    P1, EZ, tl = Y.terms(c2, k, 'XB'); u2, L2 = Y.best_L_all(P1, EZ, tl)
    s += ' | d+1: U_XB=%.3g %s' % (float(u2), 'not reached, as listed' if u2 >= 1 else 'MISMATCH')
    s += ' | table %s-%s' % (r['table_lower'], r['table_upper'])
    print(s, '%.0fs' % (time.time() - t0), flush=True)

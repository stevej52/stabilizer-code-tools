"""Controls for yz_bound.py against the public table bounds held in the map (MAP.csv, frozen codetables copy).
For each (n,d) every k with U < 1 (modes A, B, X at best L) is a claimed pure [[n,k,>=d]] code.
A claim with d > table upper bound would expose an error. Claims with d > table lower bound are counted
(they would be existence results beyond the best known table entry) and listed.
Usage: python -I -B controls.py NMAX_FULL NMAX_X [extra n list...]"""
import csv, os, sys, time
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y

MAPCSV = os.environ.get('TABLE_CSV') or sys.exit('Set TABLE_CSV to a CSV with columns n, k, table_lower, table_upper '
                                              '(and optionally upper_used), e.g. MAP.csv of the map dataset.')
T = {}
with open(MAPCSV, encoding='utf-8-sig', newline='') as f:
    for r in csv.DictReader(f):
        T[(int(r['n']), int(r['k']))] = (int(r['table_lower']), int(r['table_upper']), int(r.get('upper_used') or r['table_upper']))

def gv_plain_ok(n, k, V):
    return (V - 1) * (2 ** (n + k) - 1) < 2 ** (2 * n) - 1

def run(n, d, modes, full):
    ctx = Y.Ctx(n, d, n, need_exact_B=('X' in modes))
    V = ctx.V
    claims = {mo: [] for mo in modes}
    gv = [k for k in range(0, n - 1) if gv_plain_ok(n, k, V)]
    kstart = 0 if full else max(0, (max(gv) if gv else 0) - 2)
    for mo in modes:
        fails = 0
        for k in range(kstart, n - 1):
            P1, EZ, tl = Y.terms(ctx, k, mo)
            u, L = Y.best_L(P1, EZ, tl) if tl else (P1 + EZ, 0)
            if u < 1:
                claims[mo].append(k); fails = 0
            else:
                fails += 1
                if not full and fails >= 3: break
    return claims, gv

def main():
    nfull, nx = int(sys.argv[1]), int(sys.argv[2])
    extra = [int(a) for a in sys.argv[3:]]
    bad, beyond, nchk = [], [], 0
    t0 = time.time()
    sizes = [(n, True) for n in range(4, nfull + 1)] + [(n, False) for n in extra]
    for n, full in sizes:
        for d in range(2, n // 2 + 2):
            modes = ('A', 'B', 'X') if n <= nx else ('A', 'B')
            claims, gv = run(n, d, modes, full)
            for mo, ks in claims.items():
                for k in ks:
                    lo, up, upu = T[(n, k)]
                    nchk += 1
                    if d > min(up, upu):
                        bad.append((n, k, d, mo, lo, up, upu))
                    elif d > lo:
                        beyond.append((n, k, d, mo, lo, up, gv and k <= max(gv)))
            if not any(claims.values()) and not gv:
                break   # larger d at this n gives nothing either
        print('n=%d done (%.0fs)' % (n, time.time() - t0), flush=True)
    print('claims checked: %d' % nchk)
    print('claims above the table upper bound (errors): %d' % len(bad))
    for b in bad[:50]: print('  ERROR', b)
    print('claims above the table lower bound but within the upper bound: %d' % len(beyond))
    for b in beyond[:200]: print('  beyond', b)

if __name__ == '__main__':
    main()

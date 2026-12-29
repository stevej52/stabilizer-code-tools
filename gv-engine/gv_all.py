r"""Every row of an inventory CSV (n, k, d): does a counting bound prove a pure [[n,k,>=d]]?
Columns: plain_gv, yz_modeA, yz_tight (yes/no), margin = (largest k reached by any of the three at this n,d) - k,
in logical qubits (>= 0 means existence follows; negative: short by that many).
yz_tight: rigorous kXB from engine.py; rows with kXB < k <= kXL are settled by the fully exact count (mode X).
Usage: python -I -B gv_all.py [workers]"""
import csv, os, sys, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import engine as E, yz_bound as Y

# Input: a CSV with columns n, k, d (one row per code); output: GV-ALL.csv. Set both by environment:
INV = os.environ.get('GV_INVENTORY_CSV') or sys.exit('Set GV_INVENTORY_CSV to a CSV with columns n, k, d.')
OUT = os.environ.get('GV_OUT_CSV', 'GV-ALL.csv')

def job(nd):
    return E.nd_kmax(*nd)

def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    t0 = time.time()
    rows = list(csv.DictReader(open(INV, encoding='utf-8-sig', newline='')))
    nds = sorted({(int(r['n']), int(r['d'])) for r in rows}, key=lambda x: -x[0])
    info, logs = {}, []
    with Pool(workers) as p:
        for r in p.imap_unordered(job, nds):
            info[(r[0], r[1])] = r[2:6]
            logs += r[6]
    print('kmax for %d (n,d) pairs in %.0fs' % (len(nds), time.time() - t0), flush=True)
    # rows in the gap kXB < k <= kXL: fully exact version
    gapset = sorted({(int(r['n']), int(r['d']), int(r['k'])) for r in rows
                     if info[(int(r['n']), int(r['d']))][2] < int(r['k']) <= info[(int(r['n']), int(r['d']))][3]})
    exactX = {}
    for (n, d, k) in gapset:
        ctx = Y.Ctx(n, d, n)
        P1, EZ, tl = Y.terms(ctx, k, 'X')
        u, L = Y.best_L_all(P1, EZ, tl)
        exactX[(n, d, k)] = (u < 1, float(u))
        logs.append('fully exact X %d/%d/%d: U=%.6f (L=%d)' % (n, k, d, float(u), L))
        print(logs[-1], flush=True)
    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f)
        w.writerow(['n', 'k', 'd', 'part', 'plain_gv', 'yz_modeA', 'yz_tight', 'margin',
                    'status_word', 'gv_kmax', 'modeA_kmax', 'tight_kmax_rigorous', 'tight_kmax_possible'])
        for r in rows:
            n, k, d = int(r['n']), int(r['k']), int(r['d'])
            kgv, kA, kXB, kXL = info[(n, d)]
            tight = k <= kXB or exactX.get((n, d, k), (False,))[0]
            kt = max(kXB, k) if tight else kXB
            best = max(kgv, kA, kt)
            w.writerow([n, k, d, r['part'], 'yes' if k <= kgv else 'no', 'yes' if k <= kA else 'no',
                        'yes' if tight else 'no', best - k, r['status_word'], kgv, kA, kXB, kXL])
    for l in logs: print(l)
    print('done %.0fs' % (time.time() - t0))

if __name__ == '__main__':
    main()

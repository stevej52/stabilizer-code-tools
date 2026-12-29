r"""Whole qubit table, n = 1..256, k = 0..n: largest d proven for a pure [[n,k,>=d]] by
  gv_d (plain quantum GV), yz_modeA_d (finite Yuan-Zhu, mode A), yz_tight_d (finite Yuan-Zhu, rigorous tight version XB),
  and yz_possible_d (XL: an optimistic value; the fully exact count lies between XB and XL; reported, never used as a claim).
Compared with the map's MAP.csv (frozen codetables copy plus public/derived/ours columns).
Writes TABLE-RAISE.csv (cells where a bound exceeds the table lower bound) and TABLE-ALL-BOUNDS.csv (every cell)
in the current folder,
and prints controls and summary.  Usage: python -I -B table_raise.py [workers]"""
import csv, os, sys, time, collections
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import engine as E

MAPCSV = os.environ.get('TABLE_CSV') or sys.exit('Set TABLE_CSV to a CSV with columns n, k, table_lower, table_upper '
                                              '(and optionally upper_used), e.g. MAP.csv of the map dataset.')
HERE = os.getcwd()   # outputs go to the current folder
NMAX = 256

def job(nd):
    return E.nd_kmax(*nd)

def d_gv0(n):
    d = 1
    while E.gv_kmax(n, d + 1) >= 0:
        d += 1
    return d

def to_int(s):
    try: return int(s)
    except: return None

def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    t0 = time.time()
    pairs = []
    for n in range(1, NMAX + 1):
        for d in range(2, d_gv0(n) + 5):
            pairs.append((n, d))
    pairs.sort(key=lambda x: -x[0])
    print('pairs', len(pairs), flush=True)
    K = {}
    logs = []
    with Pool(workers) as p:
        for i, r in enumerate(p.imap_unordered(job, pairs, chunksize=4)):
            K[(r[0], r[1])] = r[2:6]
            logs += r[6]
            if i % 500 == 0:
                print('%d/%d %.0fs' % (i, len(pairs), time.time() - t0), flush=True)
    # top d of every n must be empty for all versions
    for n in range(1, NMAX + 1):
        dtop = d_gv0(n) + 4
        assert max(K[(n, dtop)]) < 0, ('extend d range', n, K[(n, dtop)])
    T = {(int(r['n']), int(r['k'])): r for r in csv.DictReader(open(MAPCSV, encoding='utf-8-sig', newline=''))}
    allrows, raise_rows, errors = [], [], []
    byn = collections.defaultdict(list)
    for (nn, d), ks in K.items():
        byn[nn].append((d, ks))
    for n in range(1, NMAX + 1):
        for k in range(0, n + 1):
            ds = [1, 1, 1, 1]
            for d, ks in byn[n]:
                for j in range(4):
                    if ks[j] >= k and d > ds[j]:
                        ds[j] = d
            gv_d, a_d, x_d, xl_d = ds
            r = T[(n, k)]
            lo, up = int(r['table_lower']), int(r['table_upper'])
            upu = to_int(r['upper_used']) or up
            cand = [(lo, 'table lower')]
            for col in ('public_d', 'derived_d', 'ours_d'):
                v = to_int(r[col])
                if v is not None:
                    src = {'public_d': 'public: ' + r['public_d_source'], 'derived_d': 'derived: ' + r['public_parent'][:120],
                           'ours_d': 'ours (' + r['ours_status'] + ')'}[col]
                    cand.append((v, src))
            bk, bsrc = max(cand, key=lambda x: x[0])
            best = max(gv_d, a_d, x_d)
            if best > min(up, upu) or (xl_d > min(up, upu) and False):
                errors.append((n, k, lo, up, upu, gv_d, a_d, x_d))
            row = [n, k, lo, up, gv_d, a_d, x_d, bk, bsrc.replace('\n', ' '), best - lo, best - bk, xl_d, upu]
            allrows.append(row)
            if best > lo:
                raise_rows.append(row)
    hdr = ['n', 'k', 'table_lower', 'table_upper', 'gv_d', 'yz_modeA_d', 'yz_tight_d', 'map_best_known_d',
           'map_best_known_source', 'raise_over_table', 'raise_over_best_known', 'yz_possible_d_exactcount_upper', 'upper_used']
    with open(os.path.join(HERE, 'TABLE-RAISE.csv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f); w.writerow(hdr); w.writerows(raise_rows)
    with open(os.path.join(HERE, 'TABLE-ALL-BOUNDS.csv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f); w.writerow(hdr); w.writerows(allrows)
    print('cells', len(allrows), 'raised', len(raise_rows), 'errors (bound above upper)', len(errors))
    for e in errors[:40]: print('  ERROR', e)
    for l in logs: print(l)
    print('done %.0fs' % (time.time() - t0))

if __name__ == '__main__':
    main()

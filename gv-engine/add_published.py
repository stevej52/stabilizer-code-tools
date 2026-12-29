r"""Add the published finite bounds (published.py, carried by CRSS 1998 Theorem 6) to our per-cell values.

Input: a CSV with columns n, k, gv_d, yz_modeA_d, yz_tight_d (the output of all_cells.py, or data/all-cells-proven-d.csv).
Output: data/all-cells-proven-d.csv with the columns
  n, k, gv_d, kkks30_d, fm_d, fm_k1_d, jx_d, yz_a1_d, best_published_d, best_published_by, best_published_flag,
  yz_modeA_d, yz_tight_d, proven_d
where every published column is already carried to fewer logical qubits and to one more qubit, best_published_d is
their largest value, and proven_d is the largest d proved by the bounds evaluated here.
No table is needed.  Usage:  python -I -B add_published.py IN.csv OUT.csv      (a few seconds)"""
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import published as Pb

COLS = ['n', 'k', 'gv_d', 'kkks30_d', 'fm_d', 'fm_k1_d', 'jx_d', 'yz_a1_d', 'best_published_d', 'best_published_by',
        'best_published_flag', 'yz_modeA_d', 'yz_tight_d', 'proven_d']
SHORT = {'kkks30': 'kkks30_d', 'fm': 'fm_d', 'fm_k1': 'fm_k1_d', 'jx': 'jx_d', 'yza1': 'yz_a1_d'}


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    ours = {(int(r['n']), int(r['k'])): r for r in csv.DictReader(open(sys.argv[1], encoding='utf-8', newline=''))}
    bp, raw, car = Pb.best_published(max(n for n, _ in ours))
    rows = []
    for key in sorted(ours):
        o, b = ours[key], bp[key]
        g, a, x = int(o['gv_d']), int(o['yz_modeA_d']), int(o['yz_tight_d'])
        row = {'n': key[0], 'k': key[1], 'gv_d': g}
        for nm, col in SHORT.items():
            v = b['vals'][nm]
            row[col] = '' if v is None else v
        row.update(best_published_d=b['best'], best_published_by=b['by'], best_published_flag=b['flag'],
                   yz_modeA_d=a, yz_tight_d=x, proven_d=max(g, a, x, b['best']))
        rows.append(row)
    with open(sys.argv[2], 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print('cells %d written to %s' % (len(rows), sys.argv[2]))


if __name__ == '__main__':
    main()

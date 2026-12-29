"""Summaries of TABLE-ALL-BOUNDS.csv (current folder) for TABLE-RAISE.md."""
import csv, os, collections
HERE = os.getcwd()   # run in the folder that holds TABLE-ALL-BOUNDS.csv
rows = list(csv.DictReader(open(os.path.join(HERE, 'TABLE-ALL-BOUNDS.csv'), encoding='utf-8', newline='')))
I = lambda r, c: int(r[c])
for r in rows:
    r['best'] = max(I(r, 'gv_d'), I(r, 'yz_modeA_d'), I(r, 'yz_tight_d'))
print('cells', len(rows))
# controls
exact = [r for r in rows if I(r, 'table_lower') == I(r, 'table_upper')]
over = [r for r in rows if r['best'] > min(I(r, 'table_upper'), I(r, 'upper_used'))]
print('ERRORS: cells with a bound above the upper bound:', len(over))
for r in over[:20]: print('  ', {k: r[k] for k in ('n', 'k', 'table_lower', 'table_upper', 'upper_used', 'gv_d', 'yz_modeA_d', 'yz_tight_d')})
ex_small = [r for r in exact if I(r, 'n') <= 40 and r['best'] >= 2]
print('control: exact table cells (lower = upper) n<=40 where a bound proves d>=2:', len(ex_small),
      ' bound = table value:', sum(1 for r in ex_small if r['best'] == I(r, 'table_lower')),
      ' bound below:', sum(1 for r in ex_small if r['best'] < I(r, 'table_lower')))
print('control: all exact cells (any n) with bound >= 2:', sum(1 for r in exact if r['best'] >= 2),
      ' reached exactly:', sum(1 for r in exact if r['best'] >= 2 and r['best'] == I(r, 'table_lower')))
R = [r for r in rows if r['best'] > I(r, 'table_lower')]
R0 = [r for r in R if I(r, 'k') == 0]
R1 = [r for r in R if I(r, 'k') >= 1]
print('raised cells: %d  (k=0: %d, k>=1: %d)' % (len(R), len(R0), len(R1)))
for name, S in (('k>=1', R1), ('k=0', R0)):
    print('==', name)
    gv_alone = [r for r in S if I(r, 'gv_d') > I(r, 'table_lower')]
    yz_only = [r for r in S if I(r, 'gv_d') <= I(r, 'table_lower')]
    a_only = [r for r in S if max(I(r, 'gv_d'), I(r, 'yz_modeA_d')) > I(r, 'table_lower')]
    print('  raised by plain GV already: %d; only by finite Yuan-Zhu: %d; raised by GV or mode A (conservative): %d'
          % (len(gv_alone), len(yz_only), len(a_only)))
    print('  raise size over table:', sorted(collections.Counter(int(r['raise_over_table']) for r in S).items()))
    bk = [r for r in S if int(r['raise_over_best_known']) > 0]
    print('  also above the map best known (public, derived, ours): %d; sizes %s' % (len(bk),
          sorted(collections.Counter(int(r['raise_over_best_known']) for r in bk).items())))
    byn = collections.Counter((min(I(r, 'n'), 256) - 1) // 50 for r in S)
    print('  by n range:', [('%d-%d' % (50 * b + 1, 50 * b + 50), c) for b, c in sorted(byn.items())])
    byd = collections.Counter(r['best'] for r in S)
    print('  by proven d:', sorted(byd.items()))
    nmin = min(I(r, 'n') for r in S) if S else None
    print('  smallest n raised:', nmin)
    top = sorted(S, key=lambda r: (-int(r['raise_over_table']), -int(r['raise_over_best_known']), I(r, 'n')))[:8]
    for r in top:
        print('   top', r['n'], r['k'], 'table', r['table_lower'], '-', r['table_upper'], 'gv', r['gv_d'], 'A', r['yz_modeA_d'],
              'tight', r['yz_tight_d'], 'best known', r['map_best_known_d'], '(' + r['map_best_known_source'][:60] + ')',
              'raise', r['raise_over_table'], 'over best known', r['raise_over_best_known'])
    topb = sorted(S, key=lambda r: (-int(r['raise_over_best_known']), -int(r['raise_over_table']), I(r, 'n')))[:5]
    for r in topb:
        print('   top-over-best-known', r['n'], r['k'], 'table', r['table_lower'], 'best', r['best'], 'best known', r['map_best_known_d'],
              'over best known', r['raise_over_best_known'], '(' + r['map_best_known_source'][:60] + ')')
poss = [r for r in rows if I(r, 'yz_possible_d_exactcount_upper') > max(r['best'], I(r, 'table_lower'))]
print('cells where the fully exact count could add a raise (not claimed):', len(poss))

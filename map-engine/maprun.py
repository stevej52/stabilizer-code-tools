"""MAP engine driver for one parent: puncture space, reachable lengths <= 256, real k by rank, places vs table.
Usage: python3 maprun.py parent.txt parent_id d seconds out_dir [table1.csv,table2.csv]
Writes out_dir/<id>.json, out_dir/<id>.cover.csv and out_dir/wit/<id>_w<w>.txt (kept sites).
Stops early (before the search) if a file STOP exists in the working folder.
"""
import sys, os, json, subprocess, csv
def load(fn):
    rows = [l.strip() for l in open(fn) if l.strip() and not l.startswith('#')]
    rows = [r.lstrip('+-') for r in rows]
    N = len(rows[0])
    V = [(sum(1 << i for i, c in enumerate(r) if c in 'XY'), sum(1 << i for i, c in enumerate(r) if c in 'ZY')) for r in rows]
    return N, V
def rank2(vecs):
    piv = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; break
    return piv
def basis_rows(V, N):
    piv = {}; out = []
    for x, z in V:
        v = x | (z << N)
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; out.append((v & ((1 << N) - 1), v >> N)); break
    return out
def kernel(vecs, N):
    piv = rank2(vecs); keys = sorted(piv)
    for h in keys:
        for h2 in keys:
            if h2 != h and (piv[h2] >> h) & 1: piv[h2] ^= piv[h]
    free = [j for j in range(N) if j not in piv]; B = []
    for f in free:
        T = 1 << f
        for h, v in piv.items():
            if (v >> f) & 1: T |= 1 << h
        B.append(T)
    return B
def table(files):
    low, up = {}, {}
    for fn in files:
        for row in csv.DictReader(open(fn, encoding='utf-8-sig')):
            try:
                key = (int(row['n']), int(row['k']))
                if key not in low: low[key] = int(row['lower']); up[key] = int(row['upper'])
            except Exception: pass
    return low, up
def main():
    pf, pid, d, secs, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    tabs = sys.argv[6].split(',') if len(sys.argv) > 6 else []
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(out, 'wit'), exist_ok=True)
    N, V = load(pf)
    V = basis_rows(V, N); m = len(V)
    for i in range(m):
        for j in range(i + 1, m):
            assert bin((V[i][0] & V[j][1]) ^ (V[i][1] & V[j][0])).count('1') % 2 == 0
    vec = [(V[a][0] & V[b][1]) ^ (V[a][1] & V[b][0]) for a in range(m) for b in range(a + 1, m)]
    K = kernel(vec, N)
    res = dict(parent=pid, file=os.path.basename(pf), n=N, checks=m, k=N - m, d=d, dimP=len(K))
    print(pid, 'n', N, 'checks', m, 'dimP', len(K), flush=True)
    if os.path.exists('STOP'): print('STOP file present'); return
    tag = os.path.join(out, pid)
    open(tag + '.basis', 'w').write('\n'.join(format(T, 'x') for T in K) + '\n')
    open(tag + '.rows', 'w').write('\n'.join(format(x, 'x') + ' ' + format(z, 'x') for x, z in V) + '\n')
    lo, hi = 2, min(256, N)
    eng = os.path.join(here, 'mapeng')
    wS = None
    if m <= 34:
        o = subprocess.run([eng, 'stab', tag + '.rows', str(N), str(N - lo)], capture_output=True, text=True).stdout.split()
        wS = int(o[1]); res['stab_min_weight'] = wS
    o = subprocess.run([eng, 'cuts', tag + '.basis', tag + '.rows', str(N), str(lo), str(hi), str(secs), '1', os.environ.get('MAP_KEEP', '24')],
                       capture_output=True, text=True)
    exh = len(K) <= 32
    hist, wit = {}, {}
    for l in o.stdout.splitlines():
        q = l.split()
        if q[0] == 'H': hist[int(q[1])] = int(q[2])
        if q[0] == 'W': wit[int(q[1])] = (int(q[2]), int(q[3], 16), int(q[4]))
    res['status'] = 'exact (all %d words of the puncture space enumerated)' % (2 ** len(K)) if exh else \
        'sampled (dimension %d): ISD plus random walks, %g s' % (len(K), secs)
    res['engine_log'] = o.stderr.strip()[-400:]
    if exh: res['hist'] = {w: c for w, c in hist.items() if w <= hi}
    cuts = {}
    for w, (rk, T, tried) in sorted(wit.items()):
        sites = [j for j in range(N) if (T >> j) & 1]; assert len(sites) == w
        # independent recheck of the rank and of membership in K
        assert all(bin(T & v).count('1') % 2 == 0 for v in vec)
        P = []
        for x, z in V:
            P.append((x & T) | ((z & T) << N))
        rk2 = len(rank2(P)); assert rk2 == rk, (w, rk, rk2)
        k_exact = exh and rk == m and (wS is not None and N - w < wS)
        cuts[w] = dict(rank=rk, k=w - rk, words_ranked=tried, k_exact=bool(k_exact))
        fn = os.path.join(out, 'wit', f'{pid}_w{w}.txt')
        open(fn, 'w').write(f'# parent {pid} ({os.path.basename(pf)}), kept sites (0-based), weight {w}, rank {rk}, k {w-rk}\n'
                            f'# hex {format(T, "x")}\n' + ' '.join(map(str, sites)) + '\n')
    res['cuts'] = cuts
    if wit: res['smallest_found'] = min(wit)
    low, up = table(tabs)
    # bracket on the smallest length: the cut [[w, >= w - checks, >= d]] must not break the table's upper bound
    br = None
    for w in range(lo, hi + 1):
        if w - m < 0: continue
        u = up.get((w, w - m))
        if u is None or u >= d: br = w; break
    res['smallest_bracket_low'] = br if not exh else (min(wit) if wit else None)
    # closure: shorten to w, extend to n (CRSS 6a), drop logicals (6c)
    rowsout = []; best = {}
    for n in range(lo, hi + 1):
        cand = [(c['k'], w) for w, c in cuts.items() if w <= n]
        if not cand: continue
        kb, w = max(cand)
        if kb < 1: continue
        best[n] = (kb, w)
        L = low.get((n, kb)); proof = 'exact' if exh and cuts[w]['k_exact'] else 'witness'
        for k in range(kb, 0, -1):
            L = low.get((n, k))
            above = L is not None and d > L
            if k < kb and not above: break
            chain = f'shorten {w}' + (f'; extend x{n-w}' if n > w else '') + (f'; k-1 x{kb-k}' if k < kb else '')
            rowsout.append(dict(n=n, k=k, d=d, parent_id=pid, chain=chain, proof=proof,
                                witness_file=f'wit/{pid}_w{w}.txt', by='map engine',
                                table_lower='' if L is None else L, above_table='yes' if above else 'no'))
    res['places_above'] = sum(1 for r in rowsout if r['above_table'] == 'yes')
    res['lengths_reached'] = sorted(cuts)
    with open(tag + '.cover.csv', 'w', newline='') as f:
        wtr = csv.DictWriter(f, fieldnames=list(rowsout[0].keys()) if rowsout else ['n']); wtr.writeheader(); wtr.writerows(rowsout)
    json.dump(res, open(tag + '.json', 'w'), indent=1)
    print(pid, res['status'], 'lengths', len(cuts), 'smallest', res.get('smallest_found'), 'above', res['places_above'], flush=True)
if __name__ == '__main__':
    main()

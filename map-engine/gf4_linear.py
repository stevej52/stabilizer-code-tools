"""Is a stabilizer code GF(4)-linear?  Input: Pauli-string rows (I/X/Y/Z) or a JSON with such rows.
GF(4)-linear (CRSS 1998, Section 2) means the stabilizer's GF(4) image is closed under multiplication by w.
With P = a.w + b.wbar (X part a, Z part b), w*P has X part b and Z part a+b: test rank(S + wS) == rank(S).
Usage: python -I engine/gf4_linear.py file [file ...]"""
import sys, json, re
def rows_of(p):
    t = open(p, encoding='utf-8', errors='ignore').read()
    if p.endswith('.json'):
        j = json.loads(t); s = json.dumps(j)
        return [m for m in re.findall(r'"([IXYZ]{8,})"', s)]
    return [l.strip() for l in t.splitlines() if re.fullmatch(r'[IXYZ]+', l.strip() or '-')]
def vec(r):
    a = b = 0
    for i, c in enumerate(r):
        if c in 'XY': a |= 1 << i
        if c in 'ZY': b |= 1 << i
    return a, b
def rank(vs):
    piv = {}; r = 0
    for v in vs:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; r += 1; break
    return r
for p in sys.argv[1:]:
    R = rows_of(p)
    if not R: print(p, 'no rows'); continue
    n = len(R[0]); V = [vec(r) for r in R]
    S = [a | (b << n) for a, b in V]; W = [b | ((a ^ b) << n) for a, b in V]
    r1 = rank(S); r2 = rank(S + W)
    print('%s n=%d rows=%d rank=%d rank_with_w=%d -> %s' % (p, n, len(R), r1, r2, 'GF(4)-linear' if r1 == r2 else 'additive, not GF(4)-linear'))

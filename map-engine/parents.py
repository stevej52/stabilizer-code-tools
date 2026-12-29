"""MAP engine: rebuild parent stabilizer matrices (rows of I,X,Y,Z) from their published recipes.
Usage: python3 parents.py OUTDIR   (writes <id>.txt for every parent it can build; prints checks)
GF(4) digits 0,1,2,3 = 0,1,w,w^2; a GF(4) row s gives Pauli rows s and w*s with 1->X, w->Z, w^2->Y.
"""
import sys, os
MUL = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
CONJ = [0,1,3,2]
def ordmod(q, n):
    o, x = 1, q % n
    while x != 1: x = x * q % n; o += 1
    return o
def factor(m):
    f, p = [], 2
    while p * p <= m:
        while m % p == 0: f.append(p); m //= p
        p += 1
    if m > 1: f.append(m)
    return sorted(set(f))
class GF2M:
    def __init__(s, M):
        s.M = M; s.Q = (1 << M) - 1
        for f in range(1 << M, 1 << (M + 1)):
            if not f & 1: continue
            s.f = f
            if s.order(2) == s.Q: break
        s.tab = M <= 22
        if s.tab:
            s.exp = [0] * (2 * s.Q); s.log = [0] * (1 << M); x = 1
            for i in range(s.Q):
                s.exp[i] = x; s.log[x] = i; x = s.mulp(x, 2)
            for i in range(s.Q, 2 * s.Q): s.exp[i] = s.exp[i - s.Q]
    def mulp(s, a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            a <<= 1
            if a >> s.M: a ^= s.f
            b >>= 1
        return r
    def powp(s, a, e):
        r = 1
        while e:
            if e & 1: r = s.mulp(r, a)
            a = s.mulp(a, a); e >>= 1
        return r
    def order(s, a):
        Q = s.Q
        if s.powp(a, Q) != 1: return 0
        for p in factor(Q):
            if s.powp(a, Q // p) == 1: return -1
        return Q
    def mul(s, a, b):
        if a == 0 or b == 0: return 0
        if not s.tab: return s.mulp(a, b)
        return s.exp[s.log[a] + s.log[b]]
def coset(e, N):
    c, x = [], e % N
    while x not in c: c.append(x); x = x * 4 % N
    return c
def cyclic_H(N, leaders):
    """r x N GF(4) parity-check matrix of the cyclic code with zeros = union of the 4-cosets of leaders."""
    M = 2 * ordmod(4, N); F = GF2M(M)
    beta = F.powp(2, F.Q // N); w = F.powp(2, F.Q // 3)
    to4 = {0: 0, 1: 1, w: 2, F.mul(w, w): 3}
    g = [1]
    E = []
    for l in leaders:
        C = coset(l, N); E += C
        p = [1]  # minimal polynomial over GF(2^M), low to high
        for j in C:
            root = F.powp(beta, j)
            q = [0] * (len(p) + 1)
            for i, a in enumerate(p):
                q[i + 1] ^= a; q[i] ^= F.mul(a, root)
            p = q
        p4 = [to4[a] for a in p]
        r = [0] * (len(g) + len(p4) - 1)
        for i, a in enumerate(g):
            for j, b in enumerate(p4): r[i + j] ^= MUL[a][b]
        g = r
    assert len(set(E)) == len(E)
    r = len(g) - 1
    cols = []; v = [1] + [0] * (r - 1)
    for j in range(N):
        cols.append(v[:]); top = v[-1]; v = [0] + v[:-1]
        if top:
            for i in range(r): v[i] ^= MUL[top][g[i]]
    assert v == [1] + [0] * (r - 1)
    return [[cols[j][i] for j in range(N)] for i in range(r)]
def gf4_to_pauli(S):
    out = []
    for s in S:
        for c in (1, 2):
            out.append(''.join('IXZY'[MUL[c][x]] for x in s))
    return out
def herm_gram(S):
    m = len(S); G = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            acc = 0
            for a, b in zip(S[i], S[j]): acc ^= MUL[a][CONJ[b]]
            G[i][j] = acc
    return G
def construction_x_e1(S):
    """Lisonek-Singh Construction X for hull deficiency e = 1: append one column a with a_i conj(a_j) = G_ij."""
    G = herm_gram(S); m = len(S)
    i0 = next(i for i in range(m) if G[i][i])
    a = [G[j][i0] for j in range(m)]  # a_j conj(a_i0) = G[j][i0] with a_i0 = 1
    for i in range(m):
        for j in range(m): assert MUL[a[i]][CONJ[a[j]]] == G[i][j], 'Gram not rank one'
    return [S[i] + [a[i]] for i in range(m)]
def vec(r): return (sum(1 << i for i, c in enumerate(r) if c in 'XY'), sum(1 << i for i, c in enumerate(r) if c in 'ZY'))
def check(rows):
    V = [vec(r) for r in rows]
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            assert bin((V[i][0] & V[j][1]) ^ (V[i][1] & V[j][0])).count('1') % 2 == 0, 'rows do not commute'
    piv = {}; rk = 0; n = len(rows[0])
    for x, z in V:
        v = x | (z << n)
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; rk += 1; break
    return n, rk
def write(outdir, pid, rows, note):
    n, rk = check(rows)
    open(os.path.join(outdir, pid + '.txt'), 'w').write('\n'.join(rows) + '\n')
    print(pid, 'n', n, 'checks', rk, 'k', n - rk, note, flush=True)
if __name__ == '__main__':
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    which = sys.argv[2:] or ['qarena455', 'qarena342', 'bch255_231']
    for pid in which:
        if pid == 'qarena455':
            S = [[CONJ[x] for x in row] for row in cyclic_H(455, [1, 3])]
            write(out, pid, gf4_to_pauli(S), 'cyclic, zeros C1 u C3 mod 455')
        if pid == 'qarena342':
            S = [[CONJ[x] for x in row] for row in cyclic_H(341, [0, 1, 9])]
            S = construction_x_e1(S)
            write(out, pid, gf4_to_pauli(S), 'Construction X (e=1) on cyclic [341,330]_4, zeros C0 u C1 u C9')
        if pid == 'bch255_231':
            S = [[CONJ[x] for x in row] for row in cyclic_H(255, [1, 2, 3])]
            write(out, pid, gf4_to_pauli(S), 'narrow-sense BCH [255,243,5]_4, zeros C1 u C2 u C3 mod 255')
        if pid.startswith('cyc'):  # cyc<N>_<l1>_<l2>... generic Hermitian cyclic
            p = pid[3:].split('_'); N = int(p[0]); L = [int(x) for x in p[1:]]
            S = [[CONJ[x] for x in row] for row in cyclic_H(N, L)]
            write(out, pid, gf4_to_pauli(S), f'cyclic, zeros {L} mod {N}')

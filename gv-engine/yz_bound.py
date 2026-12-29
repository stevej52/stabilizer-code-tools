r"""Independent finite evaluation of the Yuan-Zhu (arXiv 2611.16447, Sec. 4) existence argument
for qubit (q = 2) stabilizer codes [[n,k,d]], written for the gv-check of 28 Dec 2026.

Notation: m = n-k-1 = dimension of the random isotropic space C (paper's k-1).
B = symplectic ball of radius d-1 in F_2^{2n} (zero included), V = |B|.
F(x) = sum_{v in B} (-1)^<x,v>  depends only on w = wt(x):  F_w.

Failure probability is bounded by
  P1 = Pr[C meets B\{0}]                    <= (V-1)(2^m-1)/(2^{2n}-1)
  P2 = Pr[Z > L]                            <= E[Z]/(L+1),  E[Z] = (V-1)(2^{2n-m}-1)/(2^{2n}-1)
  P3 = sum_t (1/t!) E[#ordered witnesses with c = 0]
  P4 = sum_t (1/t!) E[#ordered witnesses with c != 0]
Three versions:
  'A'  Codex mode A formulas (paper's Lemma 4.7 / 4.8 closed forms, all V^t tuples in case c != 0)
  'B'  Codex mode B formulas (case c != 0 counts only tuples whose sum is orthogonal to each word, bounded as Codex states)
  'X'  exact version: same argument, but every probability is the exact product from the proof of
       Lemma 4.7 (not its closed form), and the c != 0 count is the exact number of t-tuples in B^t
       whose sum s is symplectically orthogonal to every member (computed by Krawtchouk transforms).
All arithmetic is exact (Python integers and Fractions).  Nothing random.
"""
from fractions import Fraction
from math import comb, factorial
import sys

def ball_chars(n, d):
    """F_w, w = 0..n: sum of coefficients of y^0..y^{d-1} in (1-y)^w (1+3y)^{n-w}.
    Computed by an explicit truncated convolution (a different route from Codex's double sum)."""
    D = d - 1
    F = []
    for w in range(n + 1):
        a = [(-1) ** j * comb(w, j) for j in range(D + 1)]
        b = [3 ** j * comb(n - w, j) for j in range(D + 1)]
        tot = 0
        for i in range(D + 1):
            for j in range(D + 1 - i):
                tot += a[i] * b[j]
        F.append(tot)
    return F

def kraw_matrix(n):
    """K[w][u] = sum over y of weight w of (-1)^<x,y>, for any x of weight u (q = 4 Krawtchouk)."""
    K = [[0] * (n + 1) for _ in range(n + 1)]
    for w in range(n + 1):
        for u in range(n + 1):
            K[w][u] = sum((-1) ** j * 3 ** (w - j) * comb(u, j) * comb(n - u, w - j)
                          for j in range(0, min(u, w) + 1))
    return K

class Ctx:
    def __init__(self, n, d, tmax, need_exact_B=True):
        self.n, self.d = n, d
        self.F = ball_chars(n, d)
        self.c = [comb(n, w) * 3 ** w for w in range(n + 1)]
        self.V = self.F[0]
        assert self.V == sum(comb(n, i) * 3 ** i for i in range(d))
        self.tmax = tmax
        four = 4 ** n
        # N_t = number of ordered t-tuples in B^t with sum zero
        self.N = {}
        for t in range(1, tmax + 1):
            s = sum(cw * fw ** t for cw, fw in zip(self.c, self.F))
            assert s % four == 0 and s >= 0
            self.N[t] = s // four
        self.P = None
        if need_exact_B:
            self._exact_orth_counts()

    def _exact_orth_counts(self):
        """P_t = #{(v_1..v_t) in B^t : <s, v_i> = 0 for all i, s = sum v_i}, exactly.
        2^t * indicator = sum_I (-1)^<a_I, b_I>, a_I, b_I partial sums over I and its complement.
        S(a,b) = sum_tuples (-1)^<a_I,b_I> = sum_x Nb(x) F(x)^a, with Nb(x) = #b-tuples summing to x."""
        n, t_max = self.n, self.tmax
        K = kraw_matrix(n)
        four = 4 ** n
        # power table Fp[a][u] = F_u^a
        Fp = [[1] * (n + 1)]
        for a in range(1, t_max + 1):
            Fp.append([x * f for x, f in zip(Fp[-1], self.F)])
        # Nb[u] for every b: Nb(x) = 4^-n sum_y F(y)^b (-1)^<x,y> = 4^-n sum_w F_w^b K[w][u]
        Nb = {}
        for b in range(1, t_max):
            Fb = Fp[b]
            row = []
            for u in range(n + 1):
                s = sum(Fb[w] * K[w][u] for w in range(n + 1))
                assert s % four == 0 and s >= 0
                row.append(s // four)
            Nb[b] = row
            assert sum(cu * r for cu, r in zip(self.c, row)) == self.V ** b
        # cN[b][u] = c_u * Nb[b][u]
        cN = {b: [cu * r for cu, r in zip(self.c, Nb[b])] for b in Nb}
        Scache = {}
        def S(a, b):
            if a > b: a, b = b, a          # S(a,b) = S(b,a)
            key = (a, b)
            if key not in Scache:
                Scache[key] = sum(x * y for x, y in zip(cN[b], Fp[a]))
            return Scache[key]
        self.P = {}
        for t in range(2, t_max + 1):
            tot = 2 * self.V ** t
            for a in range(1, t):
                tot += comb(t, a) * S(a, t - a)
            assert tot % (2 ** t) == 0 and tot >= 0
            self.P[t] = tot // 2 ** t

def lemma47_exact(dim2, m, r):
    """Product bound from the proof of Lemma 4.7 in a symplectic space of dimension dim2 (= 2N),
    random isotropic m-space, fixed r-space U:  prod_{i<m} (2^{dim2-i-r} - 2^i)/(2^{dim2-i} - 2^i), clipped at 0."""
    # factor i equals (2^{dim2-2i-r} - 1)/(2^{dim2-2i} - 1); zero or negative numerator means probability 0
    num = den = 1
    for i in range(m):
        e = dim2 - 2 * i - r
        if e <= 0:
            return Fraction(0)
        num *= 2 ** e - 1
        den *= 2 ** (dim2 - 2 * i) - 1
    return Fraction(num, den)

def terms(ctx, k, mode):
    """Return (P1, EZ, list of (t, P3_t, P4_t)) for t = 3..tmax."""
    n, V = ctx.n, ctx.V
    m = n - k - 1
    assert m >= 1
    P1 = Fraction((V - 1) * (2 ** m - 1), 2 ** (2 * n) - 1)
    EZ = Fraction((V - 1) * (2 ** (2 * n - m) - 1), 2 ** (2 * n) - 1)
    out = []
    if mode in ('A', 'B'):
        # Codex's closed forms (looser): P1 <= (V-1)2^(m-2n), EZ <= V 2^-m
        P1 = Fraction(V - 1, 2 ** (2 * n - m))
        EZ = Fraction(V, 2 ** m)
    for t in range(3, ctx.tmax + 1):
        if mode in ('A', 'B'):
            p3 = Fraction(ctx.N[t], factorial(t) * 2 ** (m * (t - 1)))
            T = (2 * V) ** t
            if mode == 'B':
                h = (t + 1) // 2
                if not hasattr(ctx, 'bsum'): ctx.bsum = {}
                if h not in ctx.bsum:
                    ctx.bsum[h] = sum(cw * abs(fw) ** h for cw, fw in zip(ctx.c, ctx.F))
                bsum = ctx.bsum[h]
                T = min(T, 2 * V ** t + (2 ** t - 2) * V ** (t - h - 1) * bsum)
            p4 = Fraction(T, factorial(t) * 2 ** (m * t + 2 * (n - m)))
        else:
            p3 = ctx.N[t] * lemma47_exact(2 * n, m, t - 1) / factorial(t)
            if mode == 'XL':            # lower value: c != 0 term dropped
                p4 = Fraction(0)
            else:
                pc = Fraction(2 ** m - 1, 2 ** (2 * n) - 1) * lemma47_exact(2 * n - 2, m - 1, t - 1)
                if mode == 'XB':        # exact products, Codex's mode-B count (valid upper bound on 2^t P_t)
                    h = (t + 1) // 2
                    bsum = sum(cw * abs(fw) ** h for cw, fw in zip(ctx.c, ctx.F))
                    T = min((2 * V) ** t, 2 * V ** t + (2 ** t - 2) * V ** (t - h - 1) * bsum)
                    p4 = Fraction(T, 2 ** t) * pc / factorial(t)
                else:                   # 'X': exact count P_t
                    p4 = ctx.P[t] * pc / factorial(t)
        out.append((t, p3, p4))
    return P1, EZ, out

def U_of_L(P1, EZ, tl, L):
    return P1 + EZ / (L + 1) + sum(p3 + p4 for (t, p3, p4) in tl if t <= L)

def best_L(P1, EZ, tl):
    best = None
    run = Fraction(0)
    for (t, p3, p4) in tl:
        run += p3 + p4
        u = P1 + EZ / (t + 1) + run
        if best is None or u < best[0]:
            best = (u, t)
    return best

def best_L_all(P1, EZ, tl):
    """As best_L, but also L = 0, 1, 2 (no dependence possible when there are at most 2 bad classes)."""
    best = min(((P1 + EZ / (L + 1)), L) for L in (0, 1, 2))
    b2 = best_L(P1, EZ, tl) if tl else None
    return min(best, b2) if b2 else best

if __name__ == '__main__':
    print('module only; see run_cases.py')

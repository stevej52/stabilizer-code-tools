"""Brute-force checks of yz_bound.py on tiny sizes (n = 2, 3, 4).
1. F_w (character sum of the ball) against direct enumeration.
2. N_t (t-tuples in B summing to 0) and P_t (t-tuples whose sum is orthogonal to each member).
3. Lemma 4.7 and Lemma 4.8 probabilities against a full enumeration of isotropic subspaces (n = 3)."""
import itertools, random, sys, os
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y

def sp(x, y, n):
    m = (1 << n) - 1
    return (bin((x & m) & (y >> n)).count('1') + bin((x >> n) & (y & m)).count('1')) & 1

def wt(x, n):
    m = (1 << n) - 1
    return bin((x & m) | (x >> n)).count('1')

def check_counts(n, d, tmax):
    ctx = Y.Ctx(n, d, tmax)
    allv = range(4 ** n)
    B = [v for v in allv if wt(v, n) <= d - 1]
    assert len(B) == ctx.V
    for x in allv:
        f = sum((-1) ** sp(x, v, n) for v in B)
        assert f == ctx.F[wt(x, n)], (n, d, x)
    for t in range(2, tmax + 1):
        N = P = 0
        for tup in itertools.product(B, repeat=t):
            s = 0
            for v in tup: s ^= v
            if s == 0: N += 1
            if all(sp(s, v, n) == 0 for v in tup): P += 1
        assert N == ctx.N[t], ('N', n, d, t, N, ctx.N[t])
        assert P == ctx.P[t], ('P', n, d, t, P, ctx.P[t])
    print('counts ok n=%d d=%d t<=%d  V=%d  N=%s  P=%s' % (n, d, tmax, ctx.V,
          [ctx.N[t] for t in range(2, tmax + 1)], [ctx.P[t] for t in range(2, tmax + 1)]))

def span(vs):
    S = {0}
    for v in vs:
        S |= {s ^ v for s in S}
    return frozenset(S)

def isotropic_subspaces(n, m):
    vecs = range(1, 4 ** n)
    seen = set()
    def rec(basis, S):
        if len(basis) == m:
            seen.add(S); return
        for v in vecs:
            if v in S: continue
            if all(sp(v, b, n) == 0 for b in basis):
                if len(basis) == 0 or v > basis[-1]:
                    rec(basis + [v], span(basis + [v]))
    rec([], frozenset({0}))
    return list(seen)

def perp(S, n):
    return frozenset(x for x in range(4 ** n) if all(sp(x, s, n) == 0 for s in S))

def check_lemmas(n, m, trials=300, seed=1):
    subs = isotropic_subspaces(n, m)
    perps = [perp(S, n) for S in subs]
    rng = random.Random(seed)
    worst47 = worst48 = Fraction(0)
    for _ in range(trials):
        r = rng.randint(1, 3)
        vs = [rng.randrange(1, 4 ** n) for _ in range(r)]
        U = span(vs)
        if len(U) != 2 ** r: continue
        cnt = sum(1 for S, P in zip(subs, perps) if U <= P and U & S == {0})
        p = Fraction(cnt, len(subs))
        b_exact = Y.lemma47_exact(2 * n, m, r)
        b_closed = Fraction(1, 2 ** (m * r))
        assert p <= b_exact <= b_closed, ('4.7', n, m, r, p, b_exact)
        worst47 = max(worst47, p / b_closed)
        # Lemma 4.8: t = r independent vectors, c = sum of all (q = 2, all lambda = 1)
        t = r
        c = 0
        for v in vs: c ^= v
        if c == 0: continue
        cnt = sum(1 for S, P in zip(subs, perps) if U <= P and (U & S) == frozenset({0, c}))
        p = Fraction(cnt, len(subs))
        b_exact = Fraction(2 ** m - 1, 4 ** n - 1) * Y.lemma47_exact(2 * n - 2, m - 1, t - 1) if m >= 1 else 0
        b_paper = Fraction(2 ** t, 2 ** (m * t + 2 * (n - m)))
        assert p <= b_exact <= b_paper, ('4.8', n, m, t, p, b_exact, b_paper)
        worst48 = max(worst48, p / b_paper)
    print('lemmas ok n=%d m=%d (%d isotropic subspaces); max ratio to closed form: 4.7 %.3f, 4.8 %.3f'
          % (n, m, len(subs), float(worst47), float(worst48)))

if __name__ == '__main__':
    check_counts(2, 2, 4)
    check_counts(2, 3, 3)
    check_counts(3, 2, 4)
    check_counts(3, 3, 3)
    check_counts(4, 2, 3)
    check_lemmas(3, 1)
    check_lemmas(3, 2)
    check_lemmas(3, 3, trials=150)
    print('all small checks passed')

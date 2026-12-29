r"""Per (n,d): largest k for which each bound proves a pure [[n,k,>=d]] (all smaller k then follow by fixing logicals).
  kgv : plain quantum GV (random isotropic (n-k)-space, union bound), exact integers
  kA  : finite Yuan-Zhu, Codex mode A (the paper's closed forms), best L
  kXB : finite Yuan-Zhu tight version, exact Lemma 4.7/4.8 products and exact E[Z], c != 0 count bounded by
        Codex's mode-B character-sum bound (a proven upper bound): RIGOROUS
  kXL : same with the c != 0 term dropped: a LOWER value of U, so k > kXL is certainly not reached by the
        fully exact version X; kXB <= k(X) <= kXL.
Decisions come from a float log2 evaluation when U < 0.999 or U > 1.001 (float error ~1e-12 relative), otherwise
from exact Fractions (yz_bound.terms).  Scan in k from 3 below the GV point; stop after 2 consecutive failures."""
import math, os, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yz_bound as Y

LN2 = math.log(2)
NEG = float('-inf')

def lg(x):
    if isinstance(x, Fraction):
        return math.log2(x.numerator) - math.log2(x.denominator)
    return math.log2(x) if x > 0 else NEG

def lg_2e_minus1(e):
    return e + math.log1p(-2.0 ** (-e)) / LN2

def ex(x):
    return 2.0 ** min(x, 1000.0) if x != NEG else 0.0

class Cheap:
    def __init__(self, n, d):
        self.n, self.d = n, d
        self.F = Y.ball_chars(n, d)
        self.c = [Y.comb(n, w) * 3 ** w for w in range(n + 1)]
        self.V = self.F[0]
        four = 4 ** n
        self.lN = {}
        pw = list(self.F)
        for t in range(1, n + 1):
            if t > 1:
                pw = [a * f for a, f in zip(pw, self.F)]
            s = sum(cw * p for cw, p in zip(self.c, pw))
            assert s % four == 0 and s >= 0
            self.lN[t] = lg(s // four)
        bs = {}
        pw = [abs(f) for f in self.F]
        for h in range(1, n // 2 + 2):
            if h > 1:
                pw = [a * abs(f) for a, f in zip(pw, self.F)]
            bs[h] = sum(cw * p for cw, p in zip(self.c, pw))
        V = self.V
        self.lT = {}
        for t in range(3, n + 1):
            h = (t + 1) // 2
            T = min((2 * V) ** t, 2 * V ** t + (2 ** t - 2) * V ** (t - h - 1) * bs[h])
            self.lT[t] = lg(T)
        self.lV = lg(V)
        self.lV1 = lg(V - 1) if V > 1 else NEG
        self.lfact = [0.0] + [math.lgamma(t + 1) / LN2 for t in range(1, n + 1)]
        self.G = {}
        acc = {0: 0.0, 1: 0.0}
        for e in range(-2, 2 * n + 3):
            if e >= 1:
                acc[e % 2] += math.log1p(-2.0 ** (-e)) / LN2
            self.G[e] = acc[e % 2]
        self.exact = None

    def gsum(self, hi, lo):   # sum of g(e) for e = lo, lo+2, ..., hi  (lo >= 1, same parity)
        return self.G[hi] - self.G[lo - 2]

    def lg_L47(self, D, m, r):
        if m <= 0:
            return 0.0
        lo_e = D - r - 2 * (m - 1)
        if lo_e <= 0:
            return NEG
        lo_f = D - 2 * (m - 1)
        return -r * m + self.gsum(D - r, lo_e) - self.gsum(D, lo_f)

    def float_U(self, k, mode):
        n = self.n
        m = n - k - 1
        if m < 1:
            return float('inf')
        if mode == 'A':
            lP1 = self.lV1 + m - 2 * n
            lEZ = self.lV - m
        else:
            lP1 = self.lV1 + lg_2e_minus1(m) - lg_2e_minus1(2 * n)
            lEZ = self.lV1 + lg_2e_minus1(2 * n - m) - lg_2e_minus1(2 * n)
        P1, EZ = ex(lP1), ex(lEZ)
        best = min(P1 + EZ / (L + 1) for L in (0, 1, 2))
        run = 0.0
        lpc = lg_2e_minus1(m) - lg_2e_minus1(2 * n)
        for t in range(3, n + 1):
            if mode == 'A':
                l3 = self.lN[t] - m * (t - 1) - self.lfact[t]
                l4 = t * self.lV + t - m * t - 2 * (n - m) - self.lfact[t]
            else:
                l3 = self.lN[t] + self.lg_L47(2 * n, m, t - 1) - self.lfact[t]
                if mode == 'XL':
                    l4 = NEG
                else:
                    l4 = self.lT[t] - t + lpc + self.lg_L47(2 * n - 2, m - 1, t - 1) - self.lfact[t]
            run += ex(l3) + ex(l4)
            u = P1 + EZ / (t + 1) + run
            if u < best:
                best = u
            if run > 2:
                break
        return best

    def exact_U(self, k, mode):
        if self.exact is None:
            self.exact = Y.Ctx(self.n, self.d, self.n, need_exact_B=False)
        P1, EZ, tl = Y.terms(self.exact, k, mode)
        u, L = Y.best_L_all(P1, EZ, tl)
        return u

    def ok(self, k, mode, log):
        u = self.float_U(k, mode)
        if u < 0.999: return True
        if u > 1.001: return False
        ue = self.exact_U(k, mode)
        log.append('exact %s %d/%d/%d float %.6f exact %.9f' % (mode, self.n, k, self.d, u, float(ue)))
        return ue < 1

def gv_kmax(n, d):
    V = sum(Y.comb(n, i) * 3 ** i for i in range(d))
    best = -1
    for k in range(0, n + 1):
        if (V - 1) * (2 ** (n + k) - 1) < 2 ** (2 * n) - 1:
            best = k
        else:
            break
    return best

def nd_kmax(n, d):
    """Return (n, d, kgv, kA, kXB, kXL, log)."""
    log = []
    kgv = gv_kmax(n, d)
    if n < 3:
        return (n, d, kgv, -1, -1, -1, log)
    ch = Cheap(n, d)
    out = []
    for mode in ('A', 'XB', 'XL'):
        kmax, fails = -1, 0
        for k in range(max(0, kgv - 3), n - 1):
            if ch.ok(k, mode, log):
                kmax, fails = k, 0
            else:
                fails += 1
                if fails >= 2:
                    break
        out.append(kmax)
    return (n, d, kgv, out[0], out[1], out[2], log)

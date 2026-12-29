r"""Tests of programs/published.py (standard library only, about 10 s).

1. The two Feng-Ma programs (fm_v, after fmall.py; fm_w, after lit_bounds.py) agree at every direct cell n <= 256.
2. KKKS Lemma 31, read with k >= 1, gives [[3,1,2]], which does not exist: the reason it is left out.
3. Yuan-Zhu Theorem A.1 at k = 0 equals the elementary count for self-dual codes, V(d) <= 2^n + 1, wherever its
   range condition 4(d - 1) < 3n allows.
4. Carrying (CRSS 1998 Theorem 6) never lowers a value, is monotone in k and n where it should be, and keeps KKKS
   Lemma 30 off k = 0.
5. Small cells by hand: Feng-Ma gives [[11,3,3]] and [[13,5,3]]; [[102,6,20]] (V(20) < 2^98)."""
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_here, os.path.dirname(_here)]          # programs/tests/ here; flat in stabilizer-code-tools
import published as Pb
from math import comb

bad = 0
cells = 0
for n in range(1, Pb.NMAX + 1):
    for k in range(0, n + 1):
        a, b = Pb.fm_v(n, k), Pb.fm_w(n, k)
        cells += a is not None
        if a != b:
            bad += 1
print('1. Feng-Ma, two programs: %d direct cells, %d disagreements' % (cells, bad))
assert bad == 0 and cells == 16129

d31 = Pb.kkks31(3, 1)
print('2. KKKS Lemma 31 at (3,1) gives d = %d; the table upper bound there is 1, so it is not used' % d31)
assert d31 == 2

bad = 0
for n in range(1, Pb.NMAX + 1):
    V = 0
    d = 1
    while True:
        V += comb(n, d - 1) * 3 ** (d - 1)            # V(d) = sum_{i<d}
        if d > n or V > 2 ** n + 1 or not 4 * (d - 1) < 3 * n:
            break
        d += 1
    lag = max(1, d - 1)
    bad += Pb.yza1(n, 0) != lag
print('3. Theorem A.1 at k = 0 against the self-dual count: %d differences' % bad)
assert bad == 0

raw = Pb.raw_all(120)
car = {nm: Pb.carry(raw[nm], Pb.PURE[nm], 120) for nm in Pb.USED}
bad = 0
for nm, C in car.items():
    for (n, k), v in C.items():
        r = raw[nm][(n, k)]
        if r is not None and (v is None or v < r):
            bad += 1
        if k >= 1 and k + 1 <= n and C.get((n, k + 1)) is not None and (v is None or v < C[(n, k + 1)]):
            bad += 1
        if k >= 1 and n >= 2 and k <= n - 1 and C.get((n - 1, k)) is not None and (v is None or v < C[(n - 1, k)]):
            bad += 1
assert all(car['kkks30'][(n, 0)] is None for n in range(1, 121))
print('4. carrying checks: %d violations; KKKS Lemma 30 never carried to k = 0' % bad)
assert bad == 0

assert Pb.fm(11, 3) == 3 and Pb.fm(13, 5) == 3 and Pb.fm(102, 6) == 20 and Pb.fm(102, 6) == Pb.fm_v(102, 6)
print('5. Feng-Ma: [[11,3,3]], [[13,5,3]], [[102,6,20]] as expected')
print('ALL PUBLISHED-BOUND TESTS PASSED')

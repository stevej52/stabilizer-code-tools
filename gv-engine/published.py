r"""Published finite existence bounds for qubit stabilizer codes [[n,k,d]] (k = logical qubits, r = n - k checks),
evaluated exactly (Python integers only) at every cell n <= NMAX, and carried to neighbouring cells by
Calderbank, Rains, Shor and Sloane (1998), Theorem 6: (c) fewer logical qubits, [[n,k,d]] -> [[n,k-1,d]] (for k >= 2
always, for k = 1 only from a pure code; a pure code stays pure), and (a) one more qubit, [[n,k,d]] -> [[n+1,k,d]]
(k >= 1; the longer code need not be pure, so it is not carried on to k = 0).

V(d) = sum_{i<d} C(n,i) 3^i (the zero word included). Each evaluator returns the largest d its condition gives at
(n, k) itself (1 if it gives nothing beyond d = 1), or None outside the statement's range.

  kkks30  Ketkar, Klappenecker, Kumar and Sarvepalli, IEEE Trans. Inf. Theory 52 (2006), arXiv:quant-ph/0508070,
          Lemma 30 (q = p = 2; the code need not be pure): k >= 1 and (2^(n+k) - 2^(n-k)) (V(d) - 1) < 4^n - 1.
  fm      Feng and Ma, IEEE Trans. Inf. Theory 50 (2004), Theorem 1.4 (pure codes; original not read, paywalled), as
          restated by Galindo and Hernando (arXiv:1403.4060), Yuan and Zhu (arXiv:2601.18590, Lemma 2.4) and Aswanth
          and Kashyap (arXiv:2610.14192): r even, 2 <= k <= n - 2, V(d) < 2^(r+2). Yuan and Zhu, arXiv:2611.16447,
          Lemma 2.6, state the range as k >= 3; fm_strict uses that narrower range. Two independent programs:
          fm_v (V(d) < 2^(r+2)) and fm_w (3 W(d) < 2^(r+2) - 1, W(d) = sum_{1<=i<d} 3^(i-1) C(n,i)).
  fm_k1   Feng and Ma, the case n odd, k = 1, as restated by Galindo and Hernando only (pure):
          2^n + 1 > sum_{1<=i<d} C(n,i) [2 * 3^(i-1) + (-1)^(i+1) 3^(i-1)].
  jx      Jin and Xing, ISIT 2011, arXiv:1308.3578, Corollary 4.3 (pure), 1 <= r <= n:
          r (V(d) - 1) prod_{i<r} (2^(2n-2i-1) - 1) < prod_{i<r} (2^(2n-2i) - 1).
  yza1    Yuan and Zhu, arXiv:2601.18590, Theorem A.1 (pure to d), 1 <= r <= n and 4(d - 1) < 3n:
          (2^(n+k) - 1) V(d) < 4^n.
  kkks31  the same paper as kkks30, Lemma 31 (F4-linear; n - k even): (2^(n+k) - 2^(n-k)) W(d) < 4^n - 1.
          NOT USED: read with k >= 1 it gives [[3,1,2]], which does not exist (see tests/test_published.py).

The evaluators fm_w, fm_k1, jx, yza1, kkks30 and kkks31 follow lit_bounds.py, and fm_v follows fmall.py, two programs
written independently on 29 December 2026 by Claude Opus 5.5 helpers (an independent literature search and an
independent reviewer). Arranged for this repository by Claude Opus 5.5."""
from math import comb

NMAX = 256
USED = ('kkks30', 'fm', 'fm_k1', 'jx', 'yza1')          # the bounds that enter best_published_d
PURE = {'kkks30': False, 'fm': True, 'fm_strict': True, 'fm_k1': True, 'jx': True, 'yza1': True, 'kkks31': False}
NAMES = {'kkks30': 'KKKS 2006 Lemma 30', 'fm': 'Feng-Ma 2004', 'fm_k1': 'Feng-Ma 2004 (n odd, k = 1)',
         'jx': 'Jin-Xing 2011', 'yza1': 'Yuan-Zhu 2026 Theorem A.1'}

_V, _W, _F1 = {}, {}, {}


def _prefix(n):
    if n not in _V:
        v, w, f = [0, 1], [0, 0], [0, 0]          # index d: sums over i < d
        for i in range(1, n + 1):
            c = comb(n, i)
            v.append(v[-1] + c * 3 ** i)
            w.append(w[-1] + c * 3 ** (i - 1))
            f.append(f[-1] + c * (2 * 3 ** (i - 1) + (3 ** (i - 1) if i % 2 else -(3 ** (i - 1)))))
        _V[n], _W[n], _F1[n] = v, w, f
    return _V[n], _W[n], _F1[n]


def _largest(ok, n):
    """Largest d in 1..n+1 with ok(d); ok must be monotone (true up to some d, false after)."""
    if not ok(2):
        return 1
    lo, hi = 2, n + 1
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if ok(mid):
            lo = mid
        else:
            hi = mid - 1
    return lo


def kkks30(n, k):
    if not 1 <= k <= n:
        return None
    V = _prefix(n)[0]
    L, R = 2 ** (n + k) - 2 ** (n - k), 4 ** n - 1
    return _largest(lambda d: L * (V[d] - 1) < R, n)


def kkks31(n, k):
    if not (1 <= k <= n and (n - k) % 2 == 0):
        return None
    W = _prefix(n)[1]
    L, R = 2 ** (n + k) - 2 ** (n - k), 4 ** n - 1
    return _largest(lambda d: L * W[d] < R, n)


def fm_w(n, k, kmin=2):
    if not (n > 2 and kmin <= k <= n - 2 and (n - k) % 2 == 0):
        return None
    W = _prefix(n)[1]
    T = 2 ** (n - k + 2) - 1
    return _largest(lambda d: 3 * W[d] < T, n)


def fm_v(n, k, kmin=2):
    r = n - k
    if not (r % 2 == 0 and 2 <= r and kmin <= k and k <= n - 2):
        return None
    V = _prefix(n)[0]
    d = 1
    while d <= n and V[d + 1] < 2 ** (r + 2):
        d += 1
    return d


fm = fm_w


def fm_strict(n, k):
    return fm_w(n, k, kmin=3)


def fm_k1(n, k):
    if not (n > 2 and k == 1 and n % 2 == 1):
        return None
    F = _prefix(n)[2]
    T = 2 ** n + 1
    return _largest(lambda d: F[d] < T, n)


def yza1(n, k):
    r = n - k
    if not 1 <= r <= n:
        return None
    V = _prefix(n)[0]
    L, R = 2 ** (n + k) - 1, 4 ** n
    return _largest(lambda d: 4 * (d - 1) < 3 * n and L * V[d] < R, n)


def jx_row(n):
    """Jin-Xing at every k of one n (the products are built once per n)."""
    V = _prefix(n)[0]
    out = {n: None}
    P = Q = 1
    for r in range(1, n + 1):
        P *= 2 ** (2 * n - 2 * (r - 1)) - 1
        Q *= 2 ** (2 * n - 2 * (r - 1) - 1) - 1
        out[n - r] = _largest(lambda d: r * (V[d] - 1) * Q < P, n)
    return out


FUNCS = {'kkks30': kkks30, 'fm': fm, 'fm_strict': fm_strict, 'fm_k1': fm_k1, 'yza1': yza1, 'kkks31': kkks31}


def raw_all(nmax=NMAX, names=('kkks30', 'fm', 'fm_strict', 'fm_k1', 'jx', 'yza1', 'kkks31')):
    """raw[name][(n, k)] = the bound's value at the cell itself (None outside its range)."""
    raw = {nm: {} for nm in names}
    for n in range(1, nmax + 1):
        jx = jx_row(n) if 'jx' in names else None
        for k in range(0, n + 1):
            for nm in names:
                raw[nm][(n, k)] = jx[k] if nm == 'jx' else FUNCS[nm](n, k)
    return raw


def carry(rawb, pure, nmax=NMAX):
    """Carry one bound by CRSS Theorem 6: C(n,k) = max over n' <= n, k' >= k (k >= 1); at k = 0 only k' >= 0 at the
    same n, and only for a pure bound (fixing the last logical qubit of a pure code)."""
    C = {}
    for n in range(1, nmax + 1):
        suf = None
        S = {}
        for k in range(n, -1, -1):
            x = rawb.get((n, k))
            if k == 0 and not pure:
                S[0] = x
                continue
            if x is not None:
                suf = x if suf is None else max(suf, x)
            S[k] = suf
        for k in range(0, n + 1):
            best = S[k]
            if k >= 1 and k <= n - 1 and C.get((n - 1, k)) is not None:
                best = C[(n - 1, k)] if best is None else max(best, C[(n - 1, k)])
            C[(n, k)] = best
    return C


def best_published(nmax=NMAX):
    """Per cell: carried value of every used bound, best_published_d, the names attaining it, and a flag when the
    value rests on the k = 2 range of Feng-Ma, on its n odd, k = 1 case, or on one or the other of the two."""
    raw = raw_all(nmax)
    car = {nm: carry(raw[nm], PURE[nm], nmax) for nm in raw}
    out = {}
    for key in car['fm']:
        vals = {nm: car[nm][key] for nm in USED}
        b = max([v for v in vals.values() if v is not None] + [1])
        by = '; '.join(NAMES[nm] for nm in USED if vals[nm] == b) if b >= 2 else ''
        strict = max([car[nm][key] for nm in USED if nm not in ('fm',) and car[nm][key] is not None]
                     + [car['fm_strict'][key] or 1, 1])
        no_k1 = max([car[nm][key] for nm in USED if nm != 'fm_k1' and car[nm][key] is not None] + [1])
        neither = max([car[nm][key] for nm in USED if nm not in ('fm', 'fm_k1') and car[nm][key] is not None]
                      + [car['fm_strict'][key] or 1, 1])
        flags = []
        if strict < b:
            flags.append('rests on the Feng-Ma range k = 2')
        if no_k1 < b:
            flags.append('rests on the Feng-Ma n odd, k = 1 case (one restatement)')
        if neither < b and not flags:
            flags.append('rests on the Feng-Ma range k = 2 or its n odd, k = 1 case (either suffices)')
        out[key] = dict(vals=vals, best=b, by=by, flag='; '.join(flags))
    return out, raw, car

"""Trial distance checker (24 December 2026). Pure standard library, Python 3.7 style.

A DESIGN is plain data: n, k and n-k strings of length n over I, X, Y, Z (the checks of a stabilizer code).
The checker answers, exactly and with no sampling:
  1. do all the checks commute, and are they independent;
  2. what is the code's distance d = the lightest Pauli that commutes with every check but is not a product of checks.
Method for the distance: every such Pauli of weight w is a product of two parts of weight ceil(w/2) and floor(w/2)
whose "signatures" agree on the checks and differ on the logical operators. All small parts are enumerated.
"""
import sys
import time
from itertools import combinations


def parse(strings):
    gens = []
    n = len(strings[0])
    for s in strings:
        if len(s) != n or any(c not in "IXYZ" for c in s):
            raise ValueError("bad check string")
        x = z = 0
        for q, c in enumerate(s):
            if c in "XY":
                x |= 1 << q
            if c in "ZY":
                z |= 1 << q
        gens.append((x, z))
    return n, gens


def pc(v):
    return bin(v).count("1")


def anti(a, b):
    return (pc(a[0] & b[1]) + pc(a[1] & b[0])) & 1


def rank_basis(vecs):
    """Gaussian elimination over GF(2) on integers. Returns the reduced independent rows (pivot -> row)."""
    piv = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return piv


def reduce(v, piv):
    while v:
        h = v.bit_length() - 1
        if h in piv:
            v ^= piv[h]
        else:
            return v
    return 0


def setup(n, gens):
    """Validate and build per-qubit signatures. Returns (k, sigX, sigZ, rbits) or raises ValueError."""
    r = len(gens)
    for i in range(r):
        for j in range(i + 1, r):
            if anti(gens[i], gens[j]):
                raise ValueError("checks %d and %d do not commute" % (i, j))
    vec = [g[0] | (g[1] << n) for g in gens]
    piv = rank_basis(vec)
    if len(piv) != r:
        raise ValueError("checks are not independent (rank %d of %d)" % (len(piv), r))
    k = n - r
    # normalizer: all Paulis commuting with every check = null space of the r x 2n matrix M[i] = (z_i | x_i)
    rows = [g[1] | (g[0] << n) for g in gens]          # dot with (x | z<<n) gives the symplectic product
    # null space by elimination on columns
    m = 2 * n
    pivrow = {}
    red = []
    for row in rows:
        red.append(row)
    # row-reduce to echelon form keeping pivots as lowest set bit
    ech = []
    used = []
    for row in red:
        for p, er in zip(used, ech):
            if (row >> p) & 1:
                row ^= er
        if row:
            p = (row & -row).bit_length() - 1
            for idx in range(len(ech)):
                if (ech[idx] >> p) & 1:
                    ech[idx] ^= row
            ech.append(row)
            used.append(p)
    free = [c for c in range(m) if c not in used]
    null = []
    for f in free:
        v = 1 << f
        for p, er in zip(used, ech):
            if (er >> f) & 1:
                v |= 1 << p
        null.append(v)
    # logical operators: a basis of the normalizer modulo the checks
    piv2 = dict(piv)
    logs = []
    for v in null:
        w = reduce(v, piv2)
        if w:
            piv2[w.bit_length() - 1] = w
            logs.append(v)
    if len(logs) != 2 * k:
        raise ValueError("internal: expected %d logical operators, found %d" % (2 * k, len(logs)))
    tests = list(gens) + [(v & ((1 << n) - 1), v >> n) for v in logs]
    sigX = []
    sigZ = []
    for q in range(n):
        sx = sz = 0
        for i, t in enumerate(tests):
            if (t[1] >> q) & 1:
                sx |= 1 << i           # X on q anticommutes with tests having Z or Y there
            if (t[0] >> q) & 1:
                sz |= 1 << i
        sigX.append(sx)
        sigZ.append(sz)
    return k, sigX, sigZ, r


def level(n, w, per):
    """Yield the signature of every Pauli of weight exactly w. per[q] = (sigX, sigZ, sigY)."""
    if w == 0:
        yield 0
        return
    if w == 1:
        for q in range(n):
            for s in per[q]:
                yield s
        return
    if w == 2:
        for a in range(n):
            pa = per[a]
            for b in range(a + 1, n):
                pb = per[b]
                for s in pa:
                    for t in pb:
                        yield s ^ t
        return
    for a in range(n - w + 1):
        pa = per[a]
        sub = per[a + 1:]
        for rest in level(n - a - 1, w - 1, sub):
            for s in pa:
                yield s ^ rest


def distance(strings, stop_at=None, time_limit=None):
    """Exact distance, or (if stop_at is given) the proof that d >= stop_at. Returns a dict."""
    t0 = time.time()
    n, gens = parse(strings)
    k, sigX, sigZ, r = setup(n, gens)
    if k == 0:
        raise ValueError("k = 0 is outside this question")
    per = [(sigX[q], sigZ[q], sigX[q] ^ sigZ[q]) for q in range(n)]
    smask = (1 << r) - 1
    table = {0: 0}                # check-signature -> logical-signature, or -1 when two different ones were seen
    stored = 0                    # weights <= stored are in the table
    w = 1
    count = 1
    while True:
        a = (w + 1) // 2
        b = w // 2
        while stored < b:
            stored += 1
            for s in level(n, stored, per):
                key = s & smask
                lv = s >> r
                old = table.get(key)
                if old is None:
                    table[key] = lv
                elif old != lv:
                    table[key] = -1
                count += 1
        for s in level(n, a, per):
            old = table.get(s & smask)
            if old is not None and (old == -1 or old != (s >> r)):
                return {"n": n, "k": k, "d": w, "exact": True, "seconds": round(time.time() - t0, 2), "table": len(table)}
        if stop_at is not None and w + 1 >= stop_at:
            return {"n": n, "k": k, "d": stop_at, "exact": False, "seconds": round(time.time() - t0, 2), "table": len(table)}
        if time_limit is not None and time.time() - t0 > time_limit:
            return {"n": n, "k": k, "d": w + 1, "exact": False, "timeout": True, "seconds": round(time.time() - t0, 2)}
        w += 1


def cyclic(first, shifts=None):
    n = len(first)
    out = []
    for s in range(n if shifts is None else shifts):
        out.append(first[-s:] + first[:-s] if s else first)
    return out


def independent_subset(strings):
    n, gens = parse(strings)
    piv = {}
    keep = []
    for s, g in zip(strings, gens):
        v = reduce(g[0] | (g[1] << n), piv)
        if v:
            piv[v.bit_length() - 1] = v
            keep.append(s)
    return keep


if __name__ == "__main__":
    tests = [
        ("five-qubit code", ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"], (5, 1, 3)),
        ("Steane", ["XIXIXIX", "IXXIIXX", "IIIXXXX", "ZIZIZIZ", "IZZIIZZ", "IIIZZZZ"], (7, 1, 3)),
        ("Shor (has weight-2 checks)", ["ZZIIIIIII", "IZZIIIIII", "IIIZZIIII", "IIIIZZIII", "IIIIIIZZI", "IIIIIIIZZ",
                                        "XXXXXXIII", "IIIXXXXXX"], (9, 1, 3)),
        ("eight-qubit code", ["XXXXXXXX", "ZZZZZZZZ", "IXIXYZYZ", "IXZYIXZY", "IYXZXZIY"], (8, 3, 3)),
        ("four-qubit code", ["XXXX", "ZZZZ"], (4, 2, 2)),
    ]
    for name, strings, want in tests:
        res = distance(strings)
        ok = (res["n"], res["k"], res["d"]) == want
        print("%-28s [[%d,%d,%d]] expected %s %s  %.2fs" % (name, res["n"], res["k"], res["d"], want, "OK" if ok else "WRONG", res["seconds"]))
    for name, strings in [("anticommuting pair", ["XI", "ZI"]), ("repeated check", ["XXXX", "ZZZZ", "YYYY"])]:
        try:
            distance(strings)
            print(name, ": accepted (WRONG)")
        except ValueError as e:
            print("%-28s rejected: %s" % (name, e))

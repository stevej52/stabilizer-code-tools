# witcheck.py: independent test of a claimed harmful string (written separately from mitm.c).
#   python -I -B witcheck.py <code file> <string or @file-with-string>
# Prints weight, whether it commutes with every check row, and whether it lies in the span of the check rows
# (GF(2) elimination on the 2n-bit vectors). Harmful = commutes with all and not in the span.
import sys


def vec(s):
    n = len(s)
    x = z = 0
    for i, ch in enumerate(s):
        if ch in "XY":
            x |= 1 << i
        if ch in "ZY":
            z |= 1 << i
    return x, z


def rows_of(path):
    out = []
    for line in open(path, encoding="ascii", errors="replace"):
        s = line.strip().lstrip("+-").upper()
        if s and not s.startswith("#") and set(s) <= set("IXYZ"):
            out.append(s)
    return out


def check(path, w):
    rows = rows_of(path)
    n = len(rows[0])
    assert len(w) == n, ("length", len(w), n)
    wx, wz = vec(w)
    comm = all((bin(wx & vz).count("1") + bin(wz & vx).count("1")) % 2 == 0 for vx, vz in map(vec, rows))
    # span test on (x | z << n)
    piv = {}
    for r in rows:
        vx, vz = vec(r)
        v = vx | (vz << n)
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                break
    t = wx | (wz << n)
    while t:
        p = t.bit_length() - 1
        if p not in piv:
            break
        t ^= piv[p]
    in_span = (t == 0)
    weight = sum(1 for c in w if c != "I")
    return dict(n=n, weight=weight, commutes_with_all=comm, in_check_span=in_span, harmful=comm and not in_span)


if __name__ == "__main__":
    s = sys.argv[2]
    if s.startswith("@"):
        s = open(s[1:]).read().strip()
    print(check(sys.argv[1], s.strip()))

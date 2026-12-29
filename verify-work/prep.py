# prep.py: read a check-string file, test it, and write the tables the C prover (mitm.c) needs.
#   python -I -B prep.py <code file> <out .bin> [--json OUT]
# Tests: all rows the same length n, letters I X Y Z only, every pair of checks commutes, GF(2) rank of the
# rows (so k = n - rank). Then a basis of the logical operators (2k strings that commute with every check,
# independent modulo the checks) is computed; an error e that commutes with every check lies in the check group
# exactly when it also commutes with all 2k logical operators. For every site q and error P in X, Z, Y the
# .bin file holds the "syndrome" bits (one per independent check) and the "logical" bits (one per logical).
import hashlib, json, struct, sys

PAULI = {"I": (0, 0), "X": (1, 0), "Z": (0, 1), "Y": (1, 1)}


def read_rows(path):
    rows = []
    for line in open(path, encoding="ascii", errors="replace"):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        s = s.lstrip("+-").replace(" ", "").replace("\t", "").replace(",", "")
        s = s.upper()
        if set(s) - set("IXYZ"):
            raise ValueError("unexpected letters in line: %r" % line[:60])
        rows.append(s)
    return rows


def vec(s):
    n = len(s)
    x = z = 0
    for i, ch in enumerate(s):
        a, b = PAULI[ch]
        if a:
            x |= 1 << i
        if b:
            z |= 1 << i
    return x | (z << n)


def symp(a, b, n):
    m = (1 << n) - 1
    return (bin((a & m) & (b >> n)).count("1") + bin((a >> n) & (b & m)).count("1")) & 1


def reduce_basis(vs):
    """Return list of independent vectors (echelon form, pivot = highest bit) and their pivots."""
    basis = {}
    for v in vs:
        while v:
            p = v.bit_length() - 1
            if p in basis:
                v ^= basis[p]
            else:
                basis[p] = v
                break
    return basis


def in_span(v, basis):
    while v:
        p = v.bit_length() - 1
        if p not in basis:
            return False
        v ^= basis[p]
    return True


def kernel_symp(gens, n):
    """All v with symp(v, g) = 0 for every g in gens: a basis (list)."""
    # constraint for g: sum_i v_x[i] g_z[i] + v_z[i] g_x[i] = 0, i.e. v . swap(g) = 0
    m = (1 << n) - 1
    cons = [((g >> n) | ((g & m) << n)) for g in gens]
    # Gaussian elimination on constraints (rows over 2n columns), reduced row echelon
    piv = []          # list of (col, row)
    rows = []
    for c in cons:
        for col, r in piv:
            if (c >> col) & 1:
                c ^= r
        if c:
            col = c.bit_length() - 1
            piv = [(pc, (pr ^ c) if (pr >> col) & 1 else pr) for pc, pr in piv]
            piv.append((col, c))
    pivcols = {pc: pr for pc, pr in piv}
    free = [j for j in range(2 * n) if j not in pivcols]
    out = []
    for f in free:
        v = 1 << f
        for pc, pr in pivcols.items():
            if (pr >> f) & 1:
                v |= 1 << pc
        out.append(v)
    return out


def analyse(path):
    raw = open(path, "rb").read()
    rows = read_rows(path)
    n = len(rows[0])
    info = {"file": path, "sha256": hashlib.sha256(raw).hexdigest(), "rows": len(rows)}
    info["length_ok"] = all(len(r) == n for r in rows)
    info["n"] = n
    if not info["length_ok"]:
        return info, None
    vs = [vec(r) for r in rows]
    bad = 0
    for i in range(len(vs)):
        for j in range(i + 1, len(vs)):
            if symp(vs[i], vs[j], n):
                bad += 1
    info["anticommuting_pairs"] = bad
    basis = reduce_basis(vs)
    rank = len(basis)
    info["rank"] = rank
    info["k"] = n - rank
    gens = list(basis.values())
    N = kernel_symp(gens, n)                    # dimension 2n - rank
    assert len(N) == 2 * n - rank
    # logical basis: extend the check basis inside N
    b2 = dict(basis)
    logs = []
    for v in N:
        w = v
        while w:
            p = w.bit_length() - 1
            if p in b2:
                w ^= b2[p]
            else:
                b2[p] = w
                logs.append(v)
                break
    info["logicals"] = len(logs)
    assert len(logs) == 2 * (n - rank), (len(logs), n - rank)
    return info, (n, gens, logs)


def site_cols(n, gens, idx_site, pauli):
    """bits: for error pauli (0=X,1=Z,2=Y) on site idx_site, the products with each vector in gens."""
    out = 0
    for i, g in enumerate(gens):
        gx = (g >> idx_site) & 1
        gz = (g >> (n + idx_site)) & 1
        if pauli == 0:
            b = gz
        elif pauli == 1:
            b = gx
        else:
            b = gx ^ gz
        if b:
            out |= 1 << i
    return out


def write_bin(out, n, gens, logs):
    r, L = len(gens), len(logs)
    W1, W2 = (r + 63) // 64, max(1, (L + 63) // 64)
    with open(out, "wb") as f:
        f.write(struct.pack("<4i", n, r, L, 0))
        for q in range(n):
            for p in range(3):
                s = site_cols(n, gens, q, p)
                l = site_cols(n, logs, q, p)
                for w in range(W1):
                    f.write(struct.pack("<Q", (s >> (64 * w)) & 0xFFFFFFFFFFFFFFFF))
                for w in range(W2):
                    f.write(struct.pack("<Q", (l >> (64 * w)) & 0xFFFFFFFFFFFFFFFF))


if __name__ == "__main__":
    path, out = sys.argv[1], sys.argv[2]
    info, data = analyse(path)
    ok = info.get("length_ok") and info.get("anticommuting_pairs", 1) == 0
    if ok and out != "-":
        n, gens, logs = data
        write_bin(out, n, gens, logs)
    if "--json" in sys.argv:
        json.dump(info, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
    print(json.dumps(info))

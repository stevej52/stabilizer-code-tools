"""Independent check of a claimed qubit stabilizer code, and where it stands against the table of best-known codes.

Usage (run from anywhere; -I because the code files are someone else's data):
    python -B -I check_code.py [--groups 7,7,7] [--ties] [--site <csv>] [--adjusted <csv>] <file> [<file> ...]

Each file holds one check string per line: letters I, X, Y, Z, with an optional + or - in front (ignored; signs do
not change the distance).  Blank lines are skipped.

Two separate methods are used, so one can catch a mistake in the other:
  method 1  qdist.py: matches half-weight pieces by their check readings (fast; good to about 100 qubits)
  method 2  plain counting of every error pattern, weight by weight (slow; stops at a budget of patterns)
A "harmful string" is one that passes every check and is not a product of the checks.  The distance is the smallest
weight at which one exists.
"""
import csv
import itertools
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                       # needed because -I leaves the script's own folder off the path
import qdist as q

# Optional comparison tables (CSV with columns n, k, lower, upper and optionally changed_from_site).
# None are shipped: pass --site <csv> for a copy of the table of best-known codes you made yourself,
# and --adjusted <csv> for one with later published results folded in. Without them the comparison is skipped.
SITE = ""
ADJUSTED = ""
DIRECT_BUDGET = 8000000                        # patterns method 2 may count (about half a minute)
COUNT_BUDGET = 20000000                        # patterns method 1 may walk to count harmful strings at one weight
L = {"I": (0, 0), "X": (1, 0), "Z": (0, 1), "Y": (1, 1)}
PROBLEMS = []                                  # files that were not a valid code, or on which the two methods disagree


def load(path):
    rows = []
    for s in open(path, encoding="utf-8-sig").read().splitlines():
        s = s.strip().lstrip("+-").strip()
        if s:
            rows.append(s)
    return rows


def read_table(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            out[(int(row["n"]), int(row["k"]))] = (int(row["lower"]), int(row["upper"]), row.get("changed_from_site", ""))
    return out


def masks(s):
    x = z = 0
    for i, c in enumerate(s):
        a, b = L[c]
        x |= a << i
        z |= b << i
    return x, z


def par(v):
    return bin(v).count("1") & 1


def reduce_basis(vecs):
    basis = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return basis


def in_span(basis, v):
    while v:
        h = v.bit_length() - 1
        if h not in basis:
            return False
        v ^= basis[h]
    return True


def comb(n, w):
    c = 1
    for i in range(w):
        c = c * (n - i) // (i + 1)
    return c


def study(name, rows, groups, ties, site, adjusted):
    print("=== %s" % name)
    lengths = set(len(s) for s in rows)
    bad = sorted(set(c for s in rows for c in s if c not in L))
    if len(lengths) != 1 or bad:
        print("    NOT A VALID LIST: line lengths %s, letters that are not I X Y Z: %s" % (sorted(lengths), bad))
        PROBLEMS.append(name)
        return None
    n = len(rows[0])
    g = [masks(s) for s in rows]
    clash = [(i + 1, j + 1) for i, j in itertools.combinations(range(len(g)), 2)
             if par(g[i][0] & g[j][1]) ^ par(g[i][1] & g[j][0])]
    basis = reduce_basis([(x << n) | z for x, z in g])
    rank = len(basis)
    k = n - rank
    print("    %d qubits, %d checks, %d independent, so %d logical qubits" % (n, len(g), rank, k))
    if clash:
        print("    NOT A CODE: %d pairs of checks do not commute, first pair: rows %d and %d" % (len(clash), clash[0][0], clash[0][1]))
        PROBLEMS.append(name)
        return None
    if rank != len(g):
        print("    NOTE: %d of the checks are products of the others" % (len(g) - rank))
    if k < 1:
        print("    k = 0: no logical qubit; the distance below is not defined for it")
        return basis
    ind = list(basis.values())
    if rank <= 20:
        gm = []
        for v in ind:
            gm.append((v >> n, v & ((1 << n) - 1)))
        minw = n
        for m in range(1, 1 << rank):
            x = z = 0
            i = 0
            mm = m
            while mm:
                if mm & 1:
                    x ^= gm[i][0]
                    z ^= gm[i][1]
                mm >>= 1
                i += 1
            w = bin(x | z).count("1")
            if w < minw:
                minw = w
        print("    lightest product of the checks: weight %d" % minw)

    # ---- method 1
    t0 = time.time()
    strings = q.independent_subset(rows) if rank != len(g) else rows
    res = q.distance(strings, time_limit=300)
    d = res["d"]
    print("    method 1 (matching halves): distance %s%d   (%.1f s)" % ("" if res["exact"] else "at least ", d, time.time() - t0))
    count1 = None
    if res["exact"] and comb(n, d) * 3 ** d <= COUNT_BUDGET:
        nn, gens = q.parse(strings)
        kk, sigX, sigZ, r = q.setup(nn, gens)
        per = [(sigX[i], sigZ[i], sigX[i] ^ sigZ[i]) for i in range(nn)]
        smask = (1 << r) - 1
        count1 = sum(1 for s in q.level(nn, d, per) if not (s & smask) and (s >> r))
        print("    method 1: %d harmful strings of weight %d" % (count1, d))

    # ---- method 2
    def syn(x, z):
        s = 0
        for i, (gx, gz) in enumerate(g):
            s |= (par(gx & z) ^ par(gz & x)) << i
        return s
    t0 = time.time()
    used = 0
    harmful = {}
    readings = {}
    occupancy = {}
    edges = []
    if groups:
        lo = 0
        for size in groups:
            edges.append((lo, lo + size))
            lo += size
    w = 0
    while True:
        cost = comb(n, w) * 3 ** w
        if used + cost > DIRECT_BUDGET:
            break
        used += cost
        cnt = 0
        for pos in itertools.combinations(range(n), w):
            for letters in itertools.product(((1, 0), (0, 1), (1, 1)), repeat=w):
                x = z = 0
                for p, (a, b) in zip(pos, letters):
                    x |= a << p
                    z |= b << p
                s = syn(x, z)
                if ties and w <= 2:
                    readings[s] = readings.get(s, 0) + 1
                if w and s == 0 and not in_span(basis, (x << n) | z):
                    cnt += 1
                    if edges:
                        t = tuple(sum(1 for p in pos if a <= p < b) for a, b in edges)
                        occupancy.setdefault(w, {})
                        occupancy[w][t] = occupancy[w].get(t, 0) + 1
        if w:
            harmful[w] = cnt
        if cnt or w >= n:
            break
        w += 1
    top = max(harmful) if harmful else 0
    found = [w for w in sorted(harmful) if harmful[w]]
    if found:
        d2 = found[0]
        print("    method 2 (plain counting): harmful strings by weight 1..%d: %s, so distance %d   (%.0f s)" % (
            top, [harmful[w] for w in range(1, top + 1)], d2, time.time() - t0))
        agree = (d2 == d and res["exact"]) and (count1 is None or count1 == harmful[d2])
        print("    THE TWO METHODS %s" % ("AGREE" if agree else "DISAGREE: do not trust either until this is explained"))
        if not agree:
            PROBLEMS.append(name)
        if edges and d2 in occupancy:
            print("    harmful strings of weight %d by how many sites they touch in each group %s: %s" % (
                d2, tuple(groups), dict(sorted(occupancy[d2].items()))))
    else:
        print("    method 2 (plain counting): none through weight %d, so distance at least %d   (%.0f s; stopped at its budget)" % (
            top, top + 1, time.time() - t0))
        print("    THE TWO METHODS %s" % ("are consistent (method 2 could not reach weight %d)" % d if d > top else "DISAGREE"))
        if d <= top:
            PROBLEMS.append(name)
    if ties and readings:
        shared = {}
        for s, c in readings.items():
            shared[c] = shared.get(c, 0) + 1
        print("    error patterns on up to two qubits: %d; different readings: %d; readings shared by 1, 2, 3... patterns: %s" % (
            sum(readings.values()), len(readings), dict(sorted(shared.items()))))

    # ---- the tables
    for label, table in (("site's table (codetables.de, as downloaded)", site), ("adjusted table (later results folded in)", adjusted)):
        if (n, k) not in table:
            print("    %s: no row for (%d, %d)" % (label, n, k))
            continue
        lo, up, note = table[(n, k)]
        if not res["exact"]:
            verdict = "distance not pinned down, cannot compare"
        elif d > up:
            verdict = "ABOVE THE PROVEN LIMIT: something is wrong with the code file or the table"
        elif d > lo:
            verdict = "ABOVE this table by %d" % (d - lo)
        elif d == lo:
            verdict = "equal to this table"
        else:
            verdict = "below this table by %d" % (lo - d)
        print("    %s: best known %d, limit %d -> %s%s" % (label, lo, up, verdict, ("   [" + note + "]") if note else ""))
    return basis


def main():
    args = sys.argv[1:]
    groups, ties, site_path, adj_path, files = None, False, SITE, ADJUSTED, []
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--groups":
            groups = [int(x) for x in args[i + 1].split(",")]
            i += 2
        elif a == "--ties":
            ties = True
            i += 1
        elif a == "--site":
            site_path = args[i + 1]
            i += 2
        elif a == "--adjusted":
            adj_path = args[i + 1]
            i += 2
        else:
            files.append(a)
            i += 1
    if not files:
        print(__doc__)
        return
    site, adjusted = read_table(site_path), read_table(adj_path)
    if not site:
        print("(no table given or found%s: comparison skipped)" % ((" at " + site_path) if site_path else ""))
    if not adjusted and adj_path:
        print("(adjusted table not found at %s)" % adj_path)
    spaces = {}
    for f in files:
        rows = load(f)
        if groups and rows and sum(groups) != len(rows[0]):
            print("--groups does not add up to the code length for %s; ignored" % f)
            b = study(os.path.basename(f), rows, None, ties, site, adjusted)
        else:
            b = study(os.path.basename(f), rows, groups, ties, site, adjusted)
        if b is not None:
            spaces[os.path.basename(f)] = (len(rows[0]), b)
    for a, b in itertools.combinations(list(spaces), 2):
        if spaces[a][0] != spaces[b][0] or len(spaces[a][1]) != len(spaces[b][1]):
            continue
        both = reduce_basis(list(spaces[a][1].values()) + list(spaces[b][1].values()))
        same = len(both) == len(spaces[a][1])
        print("%s and %s: %s" % (a, b, "the SAME code written with different checks" if same else "different codes"))
    if PROBLEMS:                                # so that a script calling this program cannot take a failure for a pass
        print("PROBLEMS with: %s" % ", ".join(PROBLEMS))
        sys.exit(1)


main()

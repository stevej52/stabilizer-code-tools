#!/usr/bin/env python
"""far_distance.py: for LONG codes of HIGH distance, where check_code.py runs out of memory.

Proves "this code has no harmful string of weight <= t" (so its distance is at least t+1), and lists every
string of weight <= t that passes all the checks, split into products of the checks and harmful ones.

    python -B -I far_distance.py <check-string file> --upto t [--threads 14] [--plan auto|halves|halves:u1|blocks:b,j]
                                 [--witness STRING] [--seed 1] [--plan-only] [--save FILE] [--keep FOLDER]

    --plan-only   print the plan, the amount of work and a rough time, then stop (use it before a long run)
    --witness     a string claimed to be harmful; it is tested, and if it has weight t+1 the distance is exact
    --seed        another number gives other sets of qubits: a second run that must give the same answer
    --save        write every string found (weight, H for harmful or P for product, the string) to this file
    --keep        leave the job and result files of far_enum.exe in this folder (to run far_enum.exe by hand)

Method (different from check_code.py, which matches two half-strings by their readings):
  N = every string that passes all the checks (2^(n+k) of them). Pick a set E of qubits. A string of N is fixed
  by what it does on E, up to a small "kernel" of strings that avoid E. So: try every Pauli pattern of weight
  <= u on E, complete it, and look at its total weight. Several sets E are used ("splits"), chosen so that every
  string of weight <= t has at most u of its qubits inside E for at least one of them:
    halves   two sets E1, E2 that together hold all qubits, with u1 + u2 = t - 1; "halves" takes the cheapest
             u1, "halves:u1" a given one; u1 = t means E1 alone, tried up to weight t (the only choice when
             E2's kernel would be too large)
    blocks   the qubits are cut into b blocks; each split leaves out j blocks; some j blocks always hold
             enough of any t qubits (pigeonhole, checked by the program over every way to spread them)
  "auto" takes the plan with the least work, where each split is charged a fixed extra (starting far_enum.exe
  costs about a tenth of a second, so a plan of thousands of tiny splits is slow: that was the 2026-12-25 "hang").
  The counting is done by far_enum.exe (C#, source far_enum.cs next to this file). The number of patterns it
  reports must equal the number there are; this program stops if it does not. Every string it reports is
  rebuilt here and tested again against the checks. Before each split the tables handed to far_enum.exe are
  tested here on random strings of N and on random light patterns.

What a clean run proves, and what it rests on: the pigeonhole plan (printed), the tables (tested each run), and
far_enum.exe trying every pattern and weighing it right (its count is checked each run). A string it reports
cannot be wrong (each is tested again here); the risk is only a string it fails to report, so for a result that
matters run a second plan or seed, which uses other sets of qubits, and compare.
Tested on 2026-12-26 (the logs and test programs are in the project record, not in this repository): the numbers of products and
of harmful strings at every weight up to t against complete lists of small codes (full_weights.py), with many
plans, seeds and thread counts; the counts at weights 3 and 4 of the 125- and 171-qubit codes against
light_by_readings.py; the distance and count against check_code.py.
The work printed counts every pattern once, times the size of the kernel for the patterns that are possible at
all (their share is measured on a sample of 2,000 patterns). It is a guide, not a promise: on 2026-12-26 a
test code made of three small codes side by side needed several times the first guess.
"""
import argparse
import itertools
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "far_enum.exe")
PAULI = {"I": (0, 0), "X": (1, 0), "Z": (0, 1), "Y": (1, 1)}
RATE = 2.3e9            # strings a second, 14 threads, the author's laptop (measured 2026-12-26); for the time guess only
SPLIT_COST = 2.0e8      # starting far_enum.exe for one split costs about as much as weighing this many strings
MAX_KERNEL = 24         # far_enum.exe lists 2^kernel strings for every pattern


def read_code(path):
    rows = []
    for line in open(path, encoding="ascii", errors="replace"):
        s = "".join(ch for ch in line.strip().upper() if ch in "IXYZ")
        if s:
            rows.append(s)
    n = len(rows[0])
    assert all(len(r) == n for r in rows), "rows of different length"
    return n, [to_vec(r, n) for r in rows]


def to_vec(s, n):
    x = z = 0
    for i, ch in enumerate(s):
        a, b = PAULI[ch]
        x |= a << i
        z |= b << i
    return x | (z << n)


def to_string(v, n):
    return "".join("IXZY"[((v >> i) & 1) + 2 * ((v >> (n + i)) & 1)] for i in range(n))


def weight(v, n):
    return bin((v | (v >> n)) & ((1 << n) - 1)).count("1")


def swap(v, n):
    m = (1 << n) - 1
    return (v >> n) | ((v & m) << n)


def commute(a, b, n):
    return bin(a & swap(b, n)).count("1") % 2 == 0


def rref(rows):
    basis = []                                   # (pivot bit, row), fully reduced
    for r in rows:
        for pc, pr in basis:
            if (r >> pc) & 1:
                r ^= pr
        if r:
            pc = r.bit_length() - 1
            basis = [(c, (x ^ r) if (x >> pc) & 1 else x) for c, x in basis]
            basis.append((pc, r))
    return basis


def in_span(v, basis):
    for pc, pr in basis:
        if (v >> pc) & 1:
            v ^= pr
    return v == 0


def nullspace(rows, ncols):
    basis = rref(rows)
    piv = {pc for pc, _ in basis}
    out = []
    for f in range(ncols):
        if f in piv:
            continue
        v = 1 << f
        for pc, pr in basis:
            if (pr >> f) & 1:
                v |= 1 << pc
        out.append(v)
    return out


def patterns(a, u):
    return sum(math.comb(a, w) * 3 ** w for w in range(1, u + 1))


def partitions(w, parts, cap=None):
    cap = w if cap is None else cap
    if parts == 0:
        if w == 0:
            yield ()
        return
    for first in range(min(w, cap), -1, -1):
        for rest in partitions(w - first, parts - 1, first):
            yield (first,) + rest


def blocks_u(t, b, j):
    """smallest u such that any w <= t qubits spread over b blocks leave at most u outside the fullest j blocks"""
    u = 0
    for w in range(1, t + 1):
        for p in partitions(w, b):
            u = max(u, w - sum(p[:j]))
    return u


def block_sizes(n, b):
    s, rem = divmod(n, b)
    return [s + 1] * rem + [s] * (b - rem)


def plan_costs(n, m, t):
    """every plan this program knows, cheapest first: (cost with the charge for each split, kind, p1, p2)"""
    half = (m + 1) // 2
    out = []
    if n - half <= 64 and half <= 64:
        for u1 in range(0, t + 1):
            u2 = t - 1 - u1
            c = patterns(half, u1) + SPLIT_COST
            if u2 >= 0:
                kd = max(0, m - 2 * (n - half))
                if kd > MAX_KERNEL or n - half < 1:
                    continue
                c += (patterns(n - half, u2) + 1) * 2 ** kd + SPLIT_COST
            out.append((c, "halves", u1, u2))
    elif n - half <= 64:
        out.append((patterns(half, t) + SPLIT_COST, "halves", t, -1))     # second set too large for far_enum.exe
    for b in range(2, 15):
        sizes = block_sizes(n, b)
        for j in range(1, b):
            u = blocks_u(t, b, j)
            c = 0
            ok = True
            for J in itertools.combinations(range(b), j):
                bs = sum(sizes[i] for i in J)
                a = half if n - bs >= half else n - bs
                kd = max(0, m - 2 * a)
                if n - a > 64 or kd > MAX_KERNEL or a < 1:
                    ok = False
                    break
                c += (patterns(a, u) + 1) * 2 ** kd + SPLIT_COST
            if ok:
                out.append((c, "blocks", b, j))
    return sorted(out)


def prepare(N, n, E, C):
    """row-reduce N on the coordinates of E; return what far_enum needs"""
    a = len(E)
    W = 2 * a
    rows = []
    for g in N:
        key = 0
        for i, qb in enumerate(E):
            key |= ((g >> qb) & 1) << (2 * i) | ((g >> (n + qb)) & 1) << (2 * i + 1)
        cx = cz = 0
        for jj, qb in enumerate(C):
            cx |= ((g >> qb) & 1) << jj
            cz |= ((g >> (n + qb)) & 1) << jj
        rows.append(key | (cx << W) | (cz << (W + 64)))
    used = [False] * len(rows)
    pivrow = {}
    for c in range(W):
        pr = next((i for i, r in enumerate(rows) if not used[i] and (r >> c) & 1), None)
        if pr is None:
            continue
        used[pr] = True
        pivrow[c] = pr
        for i in range(len(rows)):
            if i != pr and (rows[i] >> c) & 1:
                rows[i] ^= rows[pr]
    nonpiv = [c for c in range(W) if c not in pivrow]
    kernel = [rows[i] for i in range(len(rows)) if not used[i]]
    assert all(k & ((1 << W) - 1) == 0 for k in kernel)
    M64 = (1 << 64) - 1
    tags = []
    for c in range(W):
        if c in pivrow:
            r = rows[pivrow[c]]
            d = sum(((r >> pc) & 1) << jj for jj, pc in enumerate(nonpiv))
            tags.append(((r >> W) & M64, (r >> (W + 64)) & M64, d))
        else:
            tags.append((0, 0, 1 << nonpiv.index(c)))
    kern = [((k >> W) & M64, (k >> (W + 64)) & M64) for k in kernel]
    return tags, kern, len(nonpiv)


def choose_split(N, n, m, fixed_out, rest, a, rng, tries=40):
    """E = a qubits of rest (the others join fixed_out in C); pick the choice with the smallest kernel"""
    best = None
    for k in range(tries):
        order = rest[:] if k == 0 else rng.sample(rest, len(rest))
        E = sorted(order[:a])
        C = sorted(fixed_out + order[a:])
        tags, kern, q = prepare(N, n, E, C)
        if best is None or len(kern) < len(best[3]):
            best = (E, C, tags, kern, q)
        if len(kern) <= max(0, m - 2 * a):
            break
    return best


def possible_share(tags, a, u, q, rng, samples=2000):
    """the share of the patterns of weight u on E that some string of N has (their tag is zero), measured on a
    sample: 2^-q for a code without structure, more when its light strings crowd together"""
    if q == 0 or u == 0:
        return 1.0
    hit = 0
    for _ in range(samples):
        d = 0
        for i in rng.sample(range(a), min(u, a)):
            p = rng.randint(1, 3)
            if p & 1:
                d ^= tags[2 * i][2]
            if p & 2:
                d ^= tags[2 * i + 1][2]
        hit += d == 0
    return max(hit / samples, 2.0 ** -q)


def test_tables(N, Nb, n, E, C, tags, kern, rng, trials=40):
    """the tables given to far_enum.exe, tested without it: a string of N must be rebuilt from its part on E
    (up to the kernel), and a pattern on E must get tag zero exactly when some string of N has that part"""
    assert len(E) + len(C) == n and len(set(E) | set(C)) == n, "E and C do not split the qubits"

    def parts(v):
        key = 0
        for i, qb in enumerate(E):
            key |= ((v >> qb) & 1) << (2 * i) | ((v >> (n + qb)) & 1) << (2 * i + 1)
        cx = cz = 0
        for jj, qb in enumerate(C):
            cx |= ((v >> qb) & 1) << jj
            cz |= ((v >> (n + qb)) & 1) << jj
        return key, cx | (cz << 64)

    def by_tags(key):
        cx = cz = d = 0
        c = 0
        while key >> c:
            if (key >> c) & 1:
                cx ^= tags[c][0]
                cz ^= tags[c][1]
                d ^= tags[c][2]
            c += 1
        return cx | (cz << 64), d

    kb = rref([cx | (cz << 64) for cx, cz in kern])
    assert len(kb) == len(kern), "kernel strings are not independent"
    for cx, cz in kern:                                  # each kernel string, put back on its qubits, is in N
        v = 0
        for jj, qb in enumerate(C):
            v |= ((cx >> jj) & 1) << qb | ((cz >> jj) & 1) << (n + qb)
        assert v and in_span(v, Nb), "a kernel string is not in N"
    pb = rref([parts(g)[0] for g in N])
    assert len(pb) + len(kern) == len(N), "rank on E plus kernel is not the size of N"
    for _ in range(trials):
        v = 0
        for g in N:
            if rng.random() < 0.5:
                v ^= g
        key, rest = parts(v)
        got, d = by_tags(key)
        assert d == 0 and in_span(got ^ rest, kb), "tables fail to rebuild a string of N"
    for _ in range(trials):
        key = 0
        for i in rng.sample(range(len(E)), min(len(E), rng.randint(1, 4))):
            key |= rng.randint(1, 3) << (2 * i)
        got, d = by_tags(key)
        assert (d == 0) == in_span(key, pb), "tag is wrong for a light pattern"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--upto", type=int, required=True, help="t: look for every passing string of weight <= t")
    ap.add_argument("--threads", type=int, default=14)
    ap.add_argument("--plan", default="auto")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--witness", default=None, help="a string claimed to be harmful: test it")
    ap.add_argument("--show", type=int, default=3)
    ap.add_argument("--plan-only", action="store_true", help="print the plan and the work, do not run it")
    ap.add_argument("--save", default=None, help="write every string found to this file")
    ap.add_argument("--keep", default=None, help="folder in which to leave far_enum's job and result files")
    args = ap.parse_args()
    t = args.upto
    n, S = read_code(args.file)
    Sb = rref(S)
    r = len(Sb)
    k = n - r
    bad = sum(1 for i in range(len(S)) for j in range(i) if not commute(S[i], S[j], n))
    print("=== %s" % os.path.basename(args.file))
    print("    %d qubits, %d checks, %d independent, so %d logical qubits; pairs that do not commute: %d"
          % (n, len(S), r, k, bad))
    if bad:
        print("    NOT A CODE: stopped")
        return 2
    N = nullspace([swap(s, n) for s in S], 2 * n)
    m = len(N)
    assert m == n + k and all(commute(g, s, n) for g in N for s in S)
    Nb = rref(N)
    assert len(Nb) == m and all(in_span(s, Nb) for s in S)
    wit = None
    if args.witness:
        ws = "".join(ch for ch in args.witness.upper() if ch in "IXYZ")
        assert len(ws) == n, "the given string has %d letters, the code has %d qubits" % (len(ws), n)
        w = to_vec(ws, n)
        wit = (weight(w, n), all(commute(w, s, n) for s in S), in_span(w, Sb), w)
        print("    given string: weight %d, passes all checks: %s, is a product of the checks: %s"
              % wit[:3])
    costs = plan_costs(n, m, t)
    if args.plan == "auto":
        want = costs[:1]
    elif args.plan == "halves":
        want = [c for c in costs if c[1] == "halves"]
    elif args.plan.startswith("halves:"):                       # halves:u1 = first set up to weight u1
        u1 = int(args.plan.split(":")[1])
        want = [c for c in costs if c[1] == "halves" and c[2] == u1]
    else:
        b, j = (int(v) for v in args.plan.split(":")[1].split(","))
        want = [c for c in costs if c[1] == "blocks" and c[2] == b and c[3] == j]
    if not want:
        print("    NO SUCH PLAN for this code (a set of more than 64 other qubits, or a kernel above 2^%d)" % MAX_KERNEL)
        return 3
    cost, kind, p1, p2 = want[0]
    rng = random.Random(args.seed)
    perm = list(range(n))
    rng.shuffle(perm)
    half = (m + 1) // 2
    splits = []
    if kind == "halves":
        E1, C1, tags, kern, q = choose_split(N, n, m, [], perm, half, rng)
        splits.append((E1, C1, tags, kern, q, p1))
        if p2 >= 0:
            tags, kern, q = prepare(N, n, C1, E1)
            splits.append((C1, E1, tags, kern, q, p2))
            print("    plan: two sets of %d and %d qubits, tried up to weight %d and %d (any string of weight <= %d"
                  " has at most %d in the first or at most %d in the second)" % (half, n - half, p1, p2, t, p1, p2))
        else:
            assert p1 >= t
            print("    plan: one set of %d qubits, tried up to weight %d (every string of weight <= %d)" % (half, p1, t))
    else:
        b, j = p1, p2
        sizes = block_sizes(n, b)
        u = blocks_u(t, b, j)
        starts = [sum(sizes[:i]) for i in range(b + 1)]
        blocks = [perm[starts[i]:starts[i + 1]] for i in range(b)]
        assert sorted(qb for bl in blocks for qb in bl) == list(range(n))
        for J in itertools.combinations(range(b), j):
            out = [qb for i in J for qb in blocks[i]]
            rest = [qb for i in range(b) if i not in J for qb in blocks[i]]
            a = min(half, len(rest))
            E, C, tags, kern, q = choose_split(N, n, m, out, rest, a, rng)
            splits.append((E, C, tags, kern, q, u))
        print("    plan: %d blocks of %s qubits; each of the %d splits leaves out %d blocks and tries up to weight"
              " %d on the rest (any %d qubits put at least %d into some %d blocks)"
              % (b, "/".join(str(s) for s in sorted(set(sizes), reverse=True)), len(splits), j, u, t, t - u, j))
    for E, C, tags, kern, q, u in splits:
        if len(C) > 64 or q > 32 or len(kern) > MAX_KERNEL:
            print("    THIS PLAN CANNOT RUN: a split has %d other qubits (limit 64), %d tag bits (limit 32) or a kernel"
                  " of 2^%d (limit 2^%d). Try another --seed or --plan." % (len(C), q, len(kern), MAX_KERNEL))
            return 3
    erng = random.Random(args.seed + 77)
    total = sum((patterns(len(s[0]), s[5]) + 1) * max(1.0, possible_share(s[2], len(s[0]), s[5], s[4], erng)
                                                      * 2 ** len(s[3])) for s in splits)
    guess = total / RATE * 14.0 / max(1, min(args.threads, 14)) + 0.1 * len(splits)
    print("    work: about %.2e strings to weigh in %d splits, %d threads; rough time %s"
          % (total, len(splits), args.threads, "%.0f s" % guess if guess < 600 else "%.0f minutes" % (guess / 60)))
    sys.stdout.flush()
    if args.plan_only:
        print("    sizes of the kernels in the splits: %s" % " ".join(str(len(s[3])) for s in splits))
        print("    other plans (work with the charge for each split):")
        for c in costs[:8]:
            print("      %.2e  %s %s" % (c[0], c[1], ("u1=%d u2=%d" if c[1] == "halves" else "b=%d j=%d") % (c[2], c[3])))
        return 0
    found = {}
    tmp = args.keep or tempfile.mkdtemp(prefix="far_")
    os.makedirs(tmp, exist_ok=True)
    trng = random.Random(args.seed + 1000003)
    t0 = time.time()
    cpu = wall = 0.0
    try:
        for si, (E, C, tags, kern, q, u) in enumerate(splits):
            assert len(C) <= 64 and q <= 32 and len(kern) <= MAX_KERNEL, (len(C), q, len(kern))
            test_tables(N, Nb, n, E, C, tags, kern, trng)
            job = os.path.join(tmp, "job%d.txt" % si)
            outp = os.path.join(tmp, "out%d.txt" % si)
            with open(job, "w", encoding="ascii", newline="\n") as f:
                f.write("%d %d %d %d %d\n" % (len(E), u, t, q, len(kern)))
                for cx, cz, d in tags:
                    f.write("%d %d %d\n" % (cx, cz, d))
                for cx, cz in kern:
                    f.write("%d %d\n" % (cx, cz))
            subprocess.run([EXE, job, outp, str(args.threads)], check=True)
            lines = open(outp, encoding="ascii").read().split("\n")
            count = int(lines[0].split()[1])
            assert lines[0].startswith("count ") and count == patterns(len(E), u), \
                ("pattern count is off", count, patterns(len(E), u))
            reported = stored = 0
            for line in lines[1:]:
                if not line:
                    continue
                if line.startswith("time "):
                    wall += int(line.split()[1]) / 1000.0
                    cpu += int(line.split()[2]) / 1000.0
                    continue
                if line.startswith("w "):
                    reported += int(line.split()[2])
                    continue
                stored += 1
                w, path, cx, cz = line.split("|")
                v = 0
                sites = set()
                for e in (int(x) for x in path.split(",") if x):
                    qb, p = E[e // 3], e % 3
                    sites.add(qb)
                    v |= (1 << qb) if p in (0, 2) else 0
                    v |= (1 << (n + qb)) if p in (1, 2) else 0
                assert len(sites) == len([x for x in path.split(",") if x]) <= u, "a pattern uses a qubit twice"
                for jj, qb in enumerate(C):
                    v |= ((int(cx) >> jj) & 1) << qb | ((int(cz) >> jj) & 1) << (n + qb)
                assert v and weight(v, n) == int(w) <= t and all(commute(v, s, n) for s in S), "a reported string fails"
                found[v] = in_span(v, Sb)
            assert stored == reported, "more strings than this program keeps (%d of %d)" % (stored, reported)
            if len(splits) <= 30 or si % 10 == 9 or si == len(splits) - 1:
                print("    split %d of %d done: %d qubits tried to weight %d, kernel %d, %.3e patterns; %.0f s so far"
                      % (si + 1, len(splits), len(E), u, len(kern), count, time.time() - t0))
                sys.stdout.flush()
            if not args.keep:
                os.remove(job)
                os.remove(outp)
    finally:
        if not args.keep:
            shutil.rmtree(tmp, ignore_errors=True)
    harm = sorted((weight(v, n), v) for v, s in found.items() if not s)
    prod = sorted((weight(v, n), v) for v, s in found.items() if s)
    print("    far_enum.exe: %.0f s on the clock, %.0f s of processor time" % (wall, cpu))
    print("    strings of weight <= %d that pass all checks: %d (products of the checks: %d, harmful: %d)"
          % (t, len(found), len(prod), len(harm)))
    for name, lst in (("products of the checks", prod), ("harmful strings", harm)):
        by = {}
        for w, v in lst:
            by[w] = by.get(w, 0) + 1
        if by:
            print("      %s by weight: %s" % (name, ", ".join("%d of weight %d" % (c, w) for w, c in sorted(by.items()))))
        for w, v in lst[:args.show]:
            print("        weight %d: %s" % (w, to_string(v, n)))
    if args.save:
        with open(args.save, "w", encoding="ascii", newline="\n") as f:
            for w, v in sorted(harm + prod):
                f.write("%d %s %s\n" % (w, "P" if found[v] else "H", to_string(v, n)))
    if wit and wit[0] <= t and wit[1]:
        print("    the given string is %s the list" % ("IN" if wit[3] in found else "MISSING FROM"))
        assert wit[3] in found, "the list is not complete: the given string is missing"
    if harm:
        print("    RESULT: distance %d (lightest harmful string found; the list is complete up to weight %d)   (%.0f s)"
              % (harm[0][0], t, time.time() - t0))
    elif wit and wit[1] and not wit[2] and wit[0] == t + 1:
        print("    RESULT: no harmful string of weight <= %d, and the given string is harmful with weight %d:"
              " distance exactly %d   (%.0f s)" % (t, t + 1, t + 1, time.time() - t0))
    else:
        print("    RESULT: no harmful string of weight <= %d, so distance at least %d   (%.0f s)" % (t, t + 1, time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())

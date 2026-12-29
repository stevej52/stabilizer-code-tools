# build.py: build the derived matrices that the inventory marks "matrix to be built by the rule from the primary".
# Rules (Rains 1999 / Calderbank-Rains-Shor-Sloane 1998 one-step rules):
#   [[n,k-1,d]] x m : add m logical operators that commute with each other to the checks (a subcode). Every
#                     harmful string of the new code was harmful in the old one, so d does not drop. When a harmful
#                     string W of weight d of the parent is known, the added logicals are chosen to commute with W
#                     and W stays outside the new check group, so the new code keeps a harmful string of weight d.
#   [[n+1,k,d]] x m : add m new sites, each with a one-site Z check. Harmful strings are the old ones with I on
#                     the new sites, so d is unchanged (W padded with I stays harmful).
# Output: <folder>\built\n<n>_k<k>_from_n<pn>_k<pk>.txt, plus built-log.csv (row, n, k, d, local, sha256_ok)
# and built-witness.csv (row, witness string carried from the parent, or empty).
import csv, hashlib, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prep, witcheck

HERE = os.path.dirname(os.path.abspath(__file__))
# Usage: python -I -B build.py <folder> ; the folder holds PUBLISH-INVENTORY.csv (the release inventory: columns
# n, k, d, part, ...) and fetch-log.csv (row, local path of each primary matrix); output goes to <folder>/built/.
if len(sys.argv) < 2:
    sys.exit("usage: build.py <folder with PUBLISH-INVENTORY.csv and fetch-log.csv>")
PUB = sys.argv[1]
OUT = os.path.join(PUB, "built")
os.makedirs(OUT, exist_ok=True)
inv = list(csv.DictReader(open(os.path.join(PUB, "PUBLISH-INVENTORY.csv"), encoding="utf-8")))
fl = {int(r["row"]): r["local"] for r in csv.DictReader(open(os.path.join(PUB, "fetch-log.csv"), encoding="utf-8"))}


def find_parent(n, k, d):
    for i, r in enumerate(inv):
        if (int(r["n"]), int(r["k"]), int(r["d"])) == (n, k, d) and i in fl and r["part"] != "already public":
            return i
    return None


def tostr(v, n):
    return "".join("IXZY"[((v >> i) & 1) + 2 * ((v >> (n + i)) & 1)] for i in range(n))


def symp(a, b, n):
    return prep.symp(a, b, n)


def subcode(n, gens, logs, m, wit):
    """Return m mutually commuting logicals (as vectors) that commute with wit (if given) and keep wit outside."""
    basis = prep.reduce_basis(gens)
    W = ([wit] if wit is not None else []) + list(logs)
    pairs = []
    k = len(logs) // 2
    while len(pairs) < k:
        x = None
        for idx, v in enumerate(W):
            if not prep.in_span(v, basis):
                x = v; W.pop(idx); break
        assert x is not None
        y = None
        for idx, v in enumerate(W):
            if symp(x, v, n):
                y = v; W.pop(idx); break
        assert y is not None, "no partner"
        pairs.append((x, y))
        for p in (x, y):
            pv = p
            while pv:
                b = pv.bit_length() - 1
                if b in basis:
                    pv ^= basis[b]
                else:
                    basis[b] = pv
                    break
        W = [u ^ (y if symp(u, x, n) else 0) ^ (x if symp(u, y, n) else 0) for u in W]
    # pairs[0][0] is wit when given; add the "x" of pairs 1..m
    return [pairs[j][0] for j in range(1, m + 1)]


def parse_rule(s):
    m = re.match(r"(\d+)/(\d+)/(\d+) by (.*)$", s.strip())
    pn, pk, pd = int(m.group(1)), int(m.group(2)), int(m.group(3))
    sub = len_ = 0
    mm = re.search(r"\[\[n,k-1,d\]\] x(\d+)", m.group(4))
    if mm:
        sub = int(mm.group(1))
    mm = re.search(r"\[\[n\+1,k,d\]\] x(\d+)", m.group(4))
    if mm:
        len_ = int(mm.group(1))
    return pn, pk, pd, sub, len_


witfiles = {0: "wit_r0.txt", 1: "wit_r1.txt", 4: "wit_r4.txt", 5: "wit_r5.txt", 43: "wit_r43.txt", 82: "wit_r82.txt", 83: "wit_r83.txt"}
log, wlog = [], []
for i, r in enumerate(inv):
    if not r["missing_before_publication"].startswith("matrix to be built"):
        continue
    pn, pk, pd, sub, len_ = parse_rule(r["follows_from"])
    p = find_parent(pn, pk, pd)
    pfile = fl[p]
    info, (n, gens, logs) = prep.analyse(pfile)
    assert info["anticommuting_pairs"] == 0 and info["k"] == pk and n == pn
    wit = None
    if p in witfiles and os.path.exists(os.path.join(PUB, witfiles[p])):
        ws = open(os.path.join(PUB, witfiles[p])).read().strip()
        assert witcheck.check(pfile, ws)["harmful"]
        wit = prep.vec(ws)
    rows = [tostr(g, n) for g in gens]
    if sub:
        add = subcode(n, gens, logs, sub, wit)
        rows += [tostr(v, n) for v in add]
    wstr = tostr(wit, n) if wit is not None else ""
    if len_:
        rows = [s + "I" * len_ for s in rows]
        for j in range(len_):
            rows.append("I" * (n + j) + "Z" + "I" * (len_ - j - 1))
        if wstr:
            wstr += "I" * len_
    nn = n + len_
    kk = pk - sub
    assert (nn, kk) == (int(r["n"]), int(r["k"])), (nn, kk, r["n"], r["k"])
    fn = os.path.join(OUT, "n%d_k%d_from_n%d_k%d.txt" % (nn, kk, pn, pk))
    open(fn, "w", newline="\n").write("\n".join(rows) + "\n")
    i2, _ = prep.analyse(fn)
    ok = i2["anticommuting_pairs"] == 0 and i2["k"] == kk and i2["n"] == nn
    wok = witcheck.check(fn, wstr)["harmful"] if wstr else ""
    log.append((i, nn, kk, r["d"], fn, "built (sha %s)" % hashlib.sha256(open(fn, "rb").read()).hexdigest()))
    wlog.append((i, nn, kk, r["d"], p, wstr, wok, ok))
    print(i, nn, kk, r["d"], "from row", p, "ok" if ok else "BAD", "witness:", (len(wstr) and sum(c != "I" for c in wstr)) or "none", wok)
with open(os.path.join(PUB, "built-log.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["row", "n", "k", "d", "local", "sha256_ok"]); w.writerows(log)
with open(os.path.join(PUB, "built-witness.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["row", "n", "k", "d", "parent_row", "witness", "witness_harmful", "checks_ok"]); w.writerows(wlog)

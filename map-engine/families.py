"""List the standard BCH families with lengths 257..1025 and at most 60 checks (MAP families step).
(1) narrow-sense Hermitian GF(4) BCH: zeros E = union of 4-cosets of 1..delta-1, needs E and -2E disjoint.
(2) Steane-type binary BCH (CSS from C containing its dual): zeros Z = union of 2-cosets of 1..delta-1, needs Z and -Z
    disjoint; as a GF(4) code its zero set is Z (closed under doubling, so -2Z = -Z).
For each member: parameters [[N, N-2r, >= delta]], designed distance = largest delta with the same zero set.
Also looks up the LONG1 census (CENSUS.csv) for the exact distance when the class is there (r = 21..24).
Usage: python3 families.py CENSUS.csv out.csv
"""
import sys, csv, math
def cosets(N, q):
    seen, out = set(), {}
    for e in range(N):
        if e in seen: continue
        c, x = [], e
        while x not in c: c.append(x); x = x * q % N
        for y in c: seen.add(y)
        out[e] = c
    return out
def leader4(N):
    m = {}
    for l, c in cosets(N, 4).items():
        for y in c: m[y] = l
    return m
def members():
    out = []
    for N in range(257, 1026, 2):
        L4 = leader4(N)
        for kind, q in (('hermitian-GF4-BCH', 4), ('steane-binary-BCH', 2)):
            Cq = {}
            for l, c in cosets(N, q).items():
                for y in c: Cq[y] = c
            Z = set(); best = {}
            for delta in range(2, N):
                Z |= set(Cq[delta - 1])
                if len(Z) > 30: break
                neg = {(-2 * z) % N for z in Z} if q == 4 else {(-z) % N for z in Z}
                if Z & neg: break
                dd = 1
                while dd < N and dd in Z: dd += 1   # zeros 1..dd-1 consecutive: BCH bound dd
                best[frozenset(Z)] = dd
            for Zs, dd in best.items():
                if dd >= 5: out.append((kind, N, len(Zs), dd, tuple(sorted({L4[z] for z in Zs}))))
    return out
def census_lookup(fn, mem):
    want = {}
    for kind, N, r, dd, lead in mem:
        if 21 <= r <= 24: want.setdefault((N, r), []).append(lead)
    if not want: return {}
    # images of a zero set under the unit multipliers
    imgs = {}
    for (N, r), leads in want.items():
        L4 = leader4(N)
        C4 = cosets(N, 4)
        for lead in leads:
            E = set()
            for l in lead: E |= set(C4[l])
            for u in range(1, N):
                if math.gcd(u, N) != 1: continue
                name = f'{N}|' + ' '.join(map(str, sorted({L4[u * e % N] for e in E})))
                imgs[name] = (N, lead)
    found = {}
    with open(fn, newline='') as f:
        for row in csv.DictReader(f):
            if row['twist'] != 'none': continue
            nm = row['N'] + '|' + row['zero_set_leaders']
            if nm in imgs: found[imgs[nm]] = ('C%s_r%s_%s' % (row['N'], row['r'], row['zero_set_leaders'].replace(' ', '_')), row['result'])
    return found
if __name__ == '__main__':
    mem = members()
    cen = census_lookup(sys.argv[1], mem) if len(sys.argv) > 2 else {}
    with open(sys.argv[-1], 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['family', 'N', 'checks', 'k', 'designed_d', 'zero_coset_leaders_mod4', 'census_class', 'census_d'])
        for kind, N, r, dd, lead in mem:
            c = cen.get((N, lead), ('', ''))
            w.writerow([kind, N, 2 * r, N - 2 * r, dd, ' '.join(map(str, lead)), c[0], c[1]])
    print(len(mem), 'members')

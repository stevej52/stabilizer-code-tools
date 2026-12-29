"""Ketkar et al. Cor. 53 style: extend the narrow-sense GF(4) BCH(341, design 6) by a sum-zero symbol; Hermitian dual checks.
Stabilizer GF(4) rows: rows of the Hermitian dual of the extended code = (s, sum s) for s in C^perp_h, plus the all-ones row."""
import parents as P
S=[[P.CONJ[x] for x in row] for row in P.cyclic_H(341,[1,2,3,5])]
ext=[]
for s in S:
    t=0
    for x in s: t^=x
    ext.append(s+[t])
ext.append([1]*342)
P.write("catparents","ketkar342_300_7",P.gf4_to_pauli(ext),"extended narrow-sense GF(4) BCH(341, delta=6) + all-ones")

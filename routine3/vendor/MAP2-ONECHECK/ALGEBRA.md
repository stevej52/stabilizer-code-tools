# Why the extra multi-check exclusions work

All arithmetic here is binary. Work in the logical space V = N(S)/S of the active parent. It is symplectic of dimension twice the parent k. An extension by j independent commuting checks gives a totally isotropic j-dimensional space T and j independent linear forms on V, the new syndrome bits. The kernel is the orthogonal complement of T. A short logical with zero new syndrome survives unless its class lies in T.

This matters in negative proofs. The binary OR of the j linear forms must equal 1 on every tested short logical **except possibly the nonzero classes in T**. With distinct classes this permits at most 2^j − 1 exceptions. All arguments below use necessary conditions on actual subsets of the complete lists. A failed obstruction does not imply existence.

## Quadratic detector

For two bits a,b the OR is a + b + ab. As a polynomial in logical coordinates it has no constant term. Its polar, the matrix of q(x+y)+q(x)+q(y), has rank at most two since it is the sum of two rank-one matrices. Use the linear terms and all square-free pairs as features. Diagonal products reduce to linear terms.

**Two halves, quad.py.** Remove repeated classes, express the remaining classes in a basis of their span, then split a seeded permutation into disjoint halves. One half must have at most one exception. In each half the program proves either of the following.

- The equations are inconsistent even after removal of any one index. An odd dependency contradicts an all-ones right-hand side. Each position of that dependency is covered by a dependency of even length, so adding the latter removes any chosen exceptional position and leaves an odd dependency.
- Every index belongs to an even dependency. Failure at exactly one index is therefore impossible. On the full half, every interpolating quadratic has polar rank greater than two. The saved proofs of this kind have a unique interpolant.

**Binary elimination and labels, lift.cpp and larger.py.** Store the feature evaluation vectors as rows, with a column for every distinct class tested. Adjoin the all-ones vector. The program records the rank and whether the ones vector is outside the feature span. It constructs a binary parity check with one 64-bit label per class. It checks that the XOR of labels on each original feature and on the constant is zero, and exhaustively checks that no nonempty sum of at most three labels vanishes. Thus the OR cannot differ from the target in one, two or three positions. Randomness only selects proposed parity checks. The resulting proof is an exact finite calculation.

If the ones vector is outside the span this is already a contradiction. Otherwise, for a full feature rank and a full logical basis, a unique interpolant with polar rank greater than two also gives a contradiction. Where the parent checks have even weight, parity of Pauli weight descends to the quotient. Its polar is the symplectic form because on each site the parity function is X + Z + XZ. On an all-odd test list this is an interpolant, with polar rank twice the parent k.

**Commutation equation, comm.py and comm.cpp.** In the chosen logical basis let G be the symplectic Gram matrix. If the two syndrome functionals have coordinate vectors a and b, their generators pair to aᵀG⁻¹b. This is the dot product of the cross-term coefficients aᵢbⱼ + aⱼbᵢ with the strict lower triangle of G⁻¹. The required value is zero. Append that column to the feature matrix with no linear terms. The labels in this variant annihilate each augmented feature. If the XOR of the labels of all the error columns cannot be expressed as a sum of zero through three of those labels, the required right-hand side (ones on errors, zero on commutation) is impossible with three exceptions. This version needs no rank assumption. The program tests the target against zero, singles, pairs and triples using exact 64-bit equality.

## Restriction to single letters

puretest.py works with actual short words on one Pauli axis. For 169/99 the restricted quadratic equations are inconsistent and the label test excludes every nonempty change of at most three distinct classes.

For 197/157 and 201/161, let U be the space of binary supports such that the corresponding X word commutes with the stabilizer. The same U works for Z and Y. The three pure stabilizer subspaces also coincide on the binary coordinates. The program verifies that equality, the even weight of the pure stabilizers, and the orthogonality of each tested word to the checks for each of the three letters. The corresponding quotient of U has dimension k, respectively 157 and 161. Every selected binary word has odd weight seven.

On each axis the label certificate excludes changing one through three of the required values. The evaluation rank on the selected supports is 1 + k(k−1)/2. This equals the whole dimension of functions of degree at most two on the affine hyperplane of odd classes, which has dimension k−1 as an affine space. Consequently a quadratic detector equal to one on the selected words is one on **all** odd classes on that axis. This conclusion does not require uniqueness away from the hyperplane.

oddaxes.py constructs and checks an orthonormal binary basis of this quotient. Its vectors have odd weight. Taking X and Z on each vector gives a symplectic basis of the entire logical space, verified by rank. For every basis pair the X, Z and Y syndromes are nonzero. The X and Z columns of the two-bit syndrome are therefore independent, with determinant one. In a symplectic basis the commutator of the two new generators is the sum of these determinants. That sum is k modulo two, which is one in both cases. The checks cannot commute.

## Cubic detector on the three 45/13 parents

The OR of three bits is a + b + c + ab + ac + bc + abc. It has 2,951 possible linear, quadratic and cubic coefficients on the 26 logical coordinates. The leading cubic corresponds to the exterior product of the three independent functionals. It is nonzero and decomposable.

**Printed parent.** cube.py partitions the distinct classes into three disjoint blocks. In each block the labels annihilate all feature vectors and the XOR target cannot be represented by zero, one or two labels. A successful detector would require at least nine exceptions, exceeding the seven possible nonzero added classes.

**Both archive parents.** All checks are even and all selected errors are odd. On an isotropic three-space, weight parity is linear. At most four of its classes can be odd, so at most four exceptional classes matter. The labels annihilate all the feature evaluations and the constant. unique.cpp checks that in a 64-bit projection all pair sums of distinct labels, including the additional zero label, are nonzero and distinct. This excludes every dependency of size one through four. Hence the detector must be one on the whole list.

Both evaluation ranks are 2,925. The kernel has dimension 26. Let Q denote the parity quadratic on the logical space and let ℓ be a linear form. Every ℓ(1+Q) vanishes on the odd test words. For nonzero ℓ its leading cubic is ℓ wedged with the nonsingular polar form of Q. Contracting with a vector on which ℓ is one and restricting the other two arguments to ker ℓ gives the symplectic form there, of rank 24. This proves injectivity in ℓ and accounts for all 26 kernel dimensions. Every interpolant is therefore Q + ℓ(1+Q). Its leading cubic either vanishes or admits a contraction of rank at least 24. A decomposable three-form has each contraction of rank at most two. Neither possibility can be a three-check detector.

## Scope and replay

quadratic/, cubic/ and lift/ hold the calculations. Only positive proof flags contribute to ONECHECK.csv. In particular a low evaluation rank, a failed label test or an unsuccessful search is never treated as an exclusion. audit.py checks the saved words against the parent, rebuilds their quotient coordinates, checks the coordinate files and verifies the orthonormal bases. The elimination programs can be rerun from their coordinate files. For lift.exe or comm.exe give the .coords input and a fresh label path as the two arguments. Rank and proof flags are in the corresponding JSON. The reported search counts are attempts, including an attempt rejected before the final linear solve if its proposed generators are dependent.

For a faster read-only replay, build labelcheck.cpp and pass the proof stems as arguments, for example `labelcheck.exe lift/T218_178_comm lift/T222_182`. It reads the labels and coordinates directly. It accumulates the parity of each feature one error at a time and checks every possible exception set of size up to three by testing pairs against a 64-bit lookup. In the commutation case it also includes the inverse Gram constraint and the nonzero target syndrome. Run audit.py as well to bind the input vectors to the physical checks. This fast check verifies the parity certificates. The evaluation ranks used by some of the other arguments come from the elimination programs.

All these tests can use the active parent after removal of a fixed site. A new commuting check must act on such a site by either the identity or the fixed letter. Multiplying by the fixed-site stabilizer removes the latter without altering the logical check, its commutators or the independence of the extension. This gives exactly the same extension problem on the active parent.

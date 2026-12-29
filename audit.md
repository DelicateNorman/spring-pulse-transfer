# Checks on the pulse transfer problem

## Boundary and scaling conventions

The chain is unpinned. Momentum conservation forces a center of mass shift $T m_1/\sum_i m_i$ at transfer. Requiring the whole displacement to vanish would exclude this free translation. The end masses agree by reflection, so unit velocity at the receiving end already accounts for all conserved energy. The displacement differences then vanish. In the two-mass case the nonzero frequency is $\sqrt{2k_1/m_1}$. Taking the stiffest spring and the lightest equal masses gives $(T_2/\pi)^2=(1-\delta)/(2+2\delta)$, agreeing with both exact searches at ten percent tolerance.

## Analytic checks

1. The cofactor sign is different for $B$ and $J$ because the adjacent entries have opposite signs. In $B$ the lowest mode is even by positivity after undoing mass coordinates. In $J$ the largest mode is even and its two-sided frequency ordering has odd total size. Both derivations give the same reflection-sector factors used for polynomial division.
2. Differentiating $P(z)=Q(z^2)/z$ gives $P'(0)=Q'(0)$ and $P'(\pm x_i)=2Q'(y_i)$ for $i>0$. The doubled signs thus give just $W_i$. Taking consecutive monic norms yields $b_{2j-1}^2=G_jF_{j-1}/(G_{j-1}F_j)$ and $b_{2j}^2=F_{j+1}G_{j-1}/(F_jG_j)$, which telescope to (6). Reflection of the $b$ sequence interchanges the odd and even edge classes. In particular normalization by the first mass also fixes the last one.
3. The missing squared entries at the two ends have equal size and opposite signs in the double commutator. Since adjacent eigenvectors have opposite reflection signs, their pairing with the boundary term is nonzero for $r>0$. This rules out equality of a gap with two for the unscaled matrix. The comparison at large $r$ is made separately at each fixed size.
4. For a prefix of $j+\ell$ degrees, the projection at opposite signs is half the difference of the two folded projections on the positive indices. The cross block satisfies a rank-two Sylvester equation. Compressing to the range of the telescoped numerator costs at most $2L$ in trace norm and the complementary compression costs a factor at most $1/9$. Restoring the omitted zero coordinate costs at most three. These arguments include empty and full prefixes.
5. The logarithmic derivative of the squared Vandermonde factor uses each ordered pair once. The trace bounds on differences of the single-site, diagonal-product and square terms have respective factors one, two and two. Both log physical parameters involve two adjacent determinant differences and one common factor $F_1$. The resulting coefficient $360L+252$ is at most $612L$. Along the rounding segment every spectral gap is greater than $1/d$, including the gap from zero. No assumption on eigenvector localization enters this estimate.

For the exact matrix tests in algebra.py we conjugated the projections by a diagonal matrix to remove square roots. Products $P_{ij}P_{ji}$ in this representation equal the squares of entries of the symmetric projection. The log determinant derivative was also computed as the trace of the inverse moment matrix times its derivative. The tests use 11 sizes from 2 to 12, all 154 prefix projections and all 143 nonempty prefixes.

## Finite computations

The stored integer lists are prospective frequencies from an approximately diagonalized reference matrix. The forward and reverse recurrences start from those same lists. Correctness of the design depends on the intervals from the reverse recurrence and the exact parity rule. In particular, checking a velocity very close to one at a floating-point time would be insufficient.

The negative controls perturb the origin, length, parity, strict order and scale, and force a computation at insufficient precision. The reverse calculation needs to determine a strictly positive leading coefficient at every step. For the independent forward comparison the weights use integer squared nodes, which differ from the physical squared nodes by a uniform scaling. The unnormalized weight vectors differ only by a common multiplier. The resulting norm ratios are unaffected. Forward and reverse ball enclosures were compared with at least 100 bits of relative accuracy for every parameter in the eight tests. For the exact determinant comparison, conversion of rational values for containment testing was performed at more than twice the precision of the enclosures.

The exact time searches use disjoint choices of spectral representation and enumeration. With $p$ fixed the first generation rule chooses $n-2$ entries from $(p+n-1)/2-1$ choices. Equivalently the gap increments in pairs have sum $(p-n+1)/2$ across $n-1$ positions. In the second program each step checks the two ratios on all parameters seen so far. A failure is permanent since adding entries can only decrease a minimum or increase a maximum. Both searches use a strict stopping inequality, including all possible ties. They agree through all 134596 lists needed at length seven.

All six programs were rerun in a separate directory. The generated integer lists and the five verification outputs agreed with the stored files. Neither the finite tests nor the general upper estimate settle the unrestricted length question.

## Literature scope

We consulted the arXiv PDFs listed in Section 7, focusing on the following passages.

- Vaia, 2008.01685v1, Sections III–V. The classification by odd frequency spacings and inverse construction are prior work. Tables II and IV compare imbalances at finite lengths.
- Schérer, Vinet and Zhedanov, 2110.01042v1, introduction and discussion of spectral families for the mass-spring model.
- Vinet and Zhedanov, 1110.6474v2, equations (29)–(30) and the following discussion of mirror symmetry.
- Vinet and Zhedanov, 2412.02321v2, abstract and introduction on bounded couplings and high fidelity in a spin chain.
- Beckermann and Townsend, 1609.09494v1, Theorem 2.1 on singular value decay from a Sylvester equation.

We looked for near-uniform perfect mass-spring transfer, harmonic Newton's cradles, coupling imbalance and mirror state transfer. Physics Commons PC-90997 studies loss optimization in a quantum chain with a spectral diameter constraint. PC-91005 concerns sequences of hard collisions. Neither uses the simultaneous physical mass and spring bounds in the present question. We did not find an earlier resolution of the linear time bound. The search cannot establish priority.

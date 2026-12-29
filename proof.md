# How fast can a nearly uniform chain pass a pulse?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A row of masses is connected by springs, with both ends free. Launch only the first mass. Can the entire velocity pulse arrive at the last mass in time proportional to the length, with all masses and springs close to a common design?

## Question

Fix $0<\delta\le1/2$. For $n\ge2$ take $n$ masses $m_i$ and $n-1$ linear spring constants $k_i$, all in $[1-\delta,1+\delta]$ in their respective units. Impose reflection symmetry
$$
 m_i=m_{n+1-i},\qquad k_i=k_{n-i}.
$$
With displacements $u_i$ from equilibrium, the energy is
$$
 \mathcal E=\frac12\sum_{i=1}^n m_i\dot u_i^2+
             \frac12\sum_{i=1}^{n-1} k_i(u_{i+1}-u_i)^2 .
$$
There are no external forces or losses. Start from $u(0)=0$ and $\dot u(0)=e_1$, the first coordinate vector. Require at a time $T>0$
$$
 \dot u(T)=e_n,\qquad u_{i+1}(T)-u_i(T)=0\quad(1\le i<n).
$$
A common displacement is allowed, as required by conservation of momentum. Let $T_n(\delta)$ denote the infimum of such times over all admissible designs.

**For every fixed $\delta$ is there a finite $C_\delta$ with**
$$
                     T_n(\delta)\le C_\delta n\quad\text{for all }n?
$$

Our construction gives exact transfer with an extra factor of order $(\log n)^2$. The question asks whether a bounded time per mass is possible.

\newpage

## Results for review

We prove a lower bound for $n\sqrt\delta\ge2$,
$$
 T_n(\delta)\ge\frac{\pi n}{36\sqrt\delta}, \tag{1}
$$
and for every $n\ge2$ an upper bound
$$
 T_n(\delta)\le \frac{2048\pi d}{\delta}\,H L,\qquad
 d=\frac{8n}{\sqrt\delta}+n-\frac12,
 \quad H=\sum_{i=1}^{n-1}\frac1i,
 \quad L=1+\lceil\log_2(3d)\rceil. \tag{2}
$$
In particular the upper bound is $O_\delta(n\log^2 n)$ at fixed tolerance. The constants in (1) and (2) are conservative.

### Construction

1. Work with a symmetric tridiagonal matrix of order $2n-1$ whose positive eigenvalues are the natural frequencies. The zero diagonal encodes the alternating kinetic and spring energies.
2. Choose explicit entries almost constant along the chain. An identity with two commutators prevents consecutive frequencies from ever approaching each other more closely than a constant times $1/d$.
3. Move the frequencies to a grid of multiples of $\pi/T$ with alternating parities. Reconstruct the symmetric chain from these new data.
4. Bound the change in each mass and spring constant by differentiating ratios of moment determinants. A rank-two matrix equation controls the difference of two projections that occur in these ratios.

The underlying perfect-transfer criterion and the inverse spectral construction are established tools. Section 7 gives related work. The main estimates here are the gap control of Section 3 and the uniform bound on physical parameter changes in Sections 4–5.

\newpage

# 1. Frequencies and transfer

Let $N=2n-1$. Put $M=\operatorname{diag}(m_i)$ and let $K$ be the stiffness matrix, so the potential energy is $u^\top K u/2$. Define
$$
 B=M^{-1/2} K M^{-1/2}.
$$
This real symmetric tridiagonal matrix has negative adjacent entries. Its ordered eigenvalues are
$$
 0=x_0^2<x_1^2<\cdots<x_{n-1}^2 .
$$
Indeed the kernel is spanned by $(\sqrt{m_i})_i$. Eigenvectors are determined by their first coordinate using the three-term recurrence and this coordinate never vanishes on a nonzero eigenvector.

## The transfer criterion

A mode at $x_i$ has reflection parity $(-1)^i$. To see this, let $Q(y)=\det(yI-B)$ and $v_i$ be a real unit mode. Symmetry and simplicity imply $v_i(n)=\pm v_i(1)$. Comparing the residue of the $(1,n)$ resolvent entry with the cofactor formula gives
$$
 v_i(1)v_i(n)=\frac{\prod_{\ell=1}^{n-1}B_{\ell,\ell+1}}{Q'(x_i^2)}.
$$
The sign is $(-1)^i$. Evolution of the velocity in mass coordinates multiplies mode $i$ by $\cos(Tx_i)$. Since the launched velocity has nonzero projection on all modes and $m_1=m_n$, transfer is equivalent to
$$
 Tx_i/\pi\in i+2\mathbb Z,\qquad 0\le i<n. \tag{3}
$$
All nonzero frequency displacements then vanish and only the common displacement from the zero mode remains. The velocity condition also implies vanishing spring energy directly by conservation of energy.

\newpage

## A lower bound at the top of the band

For the uniform unit chain the frequencies are $x_j^0=2\sin(\pi j/(2n))$, by substitution of the vectors with entries $\cos(\pi j(\ell-1/2)/n)$ at site $\ell$. With
$$
 \gamma=\sqrt{\frac{1+\delta}{1-\delta}},
$$
the Rayleigh quotient $u^\top K u/(u^\top M u)$ is between $\gamma^{-2}$ and $\gamma^2$ times the uniform quotient. The min-max principle gives
$$
 \gamma^{-1} x_j^0\le x_j\le\gamma x_j^0 .
$$
Let $s=\lceil n\sqrt\delta\rceil$ when $n\sqrt\delta\ge2$. Then $2\le s\le n$ and
$$
 \begin{aligned}
 (s-1)\pi/T
 &\le x_{n-1}-x_{n-s}\\
 &\le 2(\gamma-\gamma^{-1})
         +2\gamma^{-1}(1-\cos(\pi s/(2n)))\\
 &\le 8\delta+\frac{\pi^2s^2}{4n^2}\le18\delta .
 \end{aligned}
$$
Here we used (3), $\gamma-\gamma^{-1}=2\delta/\sqrt{1-\delta^2}$ and $s\le2n\sqrt\delta$. Since $s-1\ge n\sqrt\delta/2$ this proves (1).

The bound comes from a group of high modes. Counting all modes across the full frequency band instead would only give $T\ge(n-1)\pi/(2\gamma)$, without the increase as the allowed variation shrinks.

\newpage

# 2. Reconstructing masses and springs

Introduce a symmetric tridiagonal matrix $J$ of size $N=2n-1$, with zero diagonal and positive adjacent entries
$$
 b_{2j-1}=\sqrt{k_j/m_j},\qquad
 b_{2j}=\sqrt{k_j/m_{j+1}},\qquad 1\le j<n .
 \tag{4}
$$
It commutes with reflection. On the odd sites the square $J^2$ gives $B$ after alternating sign changes of the coordinates. Indeed the diagonal entries are the sums of the neighboring squares and the adjacent entries in this block are $b_{2j-1}b_{2j}$. Since changing sign on every even site sends $J$ to $-J$ by conjugation, its spectrum consists of zero and the pairs $\pm x_i$, $1\le i<n$.

Conversely every such $J$ gives a chain by choosing $m_1=1$ and then
$$
 k_j=m_j b_{2j-1}^2,\qquad m_{j+1}=k_j/b_{2j}^2. \tag{5}
$$
Reflection of the $b$'s exchanges odd and even indices because $N$ is odd. Thus $m_n=1$ by the product formula, and reflection preserves all reconstructed parameters by uniqueness in (5).

## From nodes to a symmetric matrix

Here are details to fix the normalization. Use the $N$ distinct real nodes
$$
 \xi_i=x_i,\quad \xi_{-i}=-x_i\ (1\le i<n),\qquad \xi_0=0 ,
$$
ordered by index. Set $P(z)=\prod_i(z-\xi_i)$, and assign the unnormalized positive weights $w_i=1/|P'(\xi_i)|$. Orthonormalize $1,z,\ldots,z^{N-1}$ in these weights with positive leading coefficients, giving polynomials $p_j$, $0\le j<N$.

\newpage

Multiplication by $z$ on the nodes has a symmetric tridiagonal matrix $J$ in this basis, by orthogonality to lower degrees. Its adjacent entries are positive by the leading coefficients and its diagonal vanishes by parity. Its normalized eigenvectors are the columns of
$$
 U_{ji}=\sqrt{w_i}\,p_j(\xi_i),\qquad 0\le j<N .
$$
Here the polynomial rows start at zero, with degree $j$ corresponding to site $j+1$ of $J$.

The vector with entries $\operatorname{sign}(P'(\xi_i))\sqrt{w_i}$ is orthogonal to the first $N-1$ rows by the leading coefficient in Lagrange interpolation. Consequently the first and last rows of $U$ have equal absolute values. The matrix is reflection symmetric because a tridiagonal symmetric matrix with positive adjacent entries is determined by its eigenvalues and the squares in the first row of its orthogonal eigenvector matrix. Indeed orthogonalizing the successive powers acting on the first coordinate returns exactly the successive coordinate vectors. Reflection therefore gives back the same matrix.

Conversely, reflection symmetry forces the squares of the first components to be proportional to $1/|P'(\xi_i)|$ by the cofactor formula of Section 1. This proves uniqueness. All formulas depend smoothly on distinct ordered positive $x_i$.

## Moment determinants

Write $y_i=x_i^2$ for $0\le i<n$. Since $Q(y)=\prod_i(y-y_i)$ and $P(z)=Q(z^2)/z$,
$$
 W_i=\frac{1}{|Q'(y_i)|}=
 \begin{cases}
 w_0,&i=0,\\
 w_i+w_{-i},&i>0.
 \end{cases}
$$
Thus the even polynomials in $z$ reduce to polynomials in $y$ with weights $W_i$, and odd polynomials to $z$ times polynomials in $y$ with weights $y_i W_i$.

\newpage

Define the determinants of the Gram matrices for these two systems by
$$
 F_j=\det\left[\sum_i W_i y_i^{s+t}\right]_{0\le s,t<j},\qquad
 G_j=\det\left[\sum_i W_i y_i^{s+t+1}\right]_{0\le s,t<j}.
$$
Use $F_0=G_0=1$ and the constant monomial equal to one at zero. We use $F_j$ through $j=n$ and $G_j$ through $j=n-1$, so all are positive.

The squared norms of the monic orthogonal polynomials of degrees $2j,2j+1$ in $z$ are respectively $F_{j+1}/F_j$ and $G_{j+1}/G_j$ when the degrees exist. This follows by triangular elimination of the preceding monomials in the same parity. The consecutive ratios give $b_\ell^2$ from norm at degree $\ell$ divided by norm at degree $\ell-1$. Substitution in (5) yields
$$
 \boxed{\displaystyle
 m_{j+1}=F_1\frac{G_j^2}{F_jF_{j+1}},\qquad
 k_{j+1}=F_1\frac{G_jG_{j+1}}{F_{j+1}^2}.} \tag{6}
$$
The first formula holds for $0\le j\le n-1$, the second for $0\le j\le n-2$.

The expressions keep physical parameters as ratios of a few determinants. Bounding the variation of every $b_\ell$ and then multiplying the individual worst cases in (5) could introduce an extra factor linear in the length. We will compare the determinants of opposite parities directly.

\newpage

# 3. A nearly constant reference matrix

Let $r>0$, $d=r+N/2$ and choose
$$
 b_j=\frac{\sqrt{(r+j)(r+N-j)}}{d},\qquad 1\le j<N.
 \tag{7}
$$
When $r$ is a positive integer these are a scaled central segment of the tridiagonal matrix with adjacent entries $\sqrt{i(N+2r-i)}$. The following argument applies to every real $r>0$.

## Gap bound

All consecutive eigenvalues of $J$ in (7) have gap strictly greater than $2/d$. For the proof use $A=dJ$ and put $X_{jj}=j-(N+1)/2$ for the diagonal matrix $X$ with site indices $1,\ldots,N$. Direct multiplication gives
$$
 [A,[A,X]]=4X+2r(r+N)(e_N e_N^\top-e_1e_1^\top).
 \tag{8}
$$
In fact the second off-diagonals vanish because the diagonal of $X$ is affine. Each interior diagonal is twice the difference of the previous and next squared adjacent entries of $A$. At either end the missing square would have been $r(r+N)$.

For real unit eigenvectors $v,w$ at neighboring eigenvalues $\lambda,\mu$ of $A$, the reflection signs are opposite by the cofactor argument. Thus
$$
 ((\lambda-\mu)^2-4)v^\top Xw
   =-4r(r+N)v_1w_1\ne0 .
$$
No consecutive gap equals two. For fixed $N$ as $r\to\infty$ the matrix $A/r$ tends to the path matrix with all adjacent entries one and diagonal zero. This limiting matrix has simple spectrum. Hence all gaps of $A$ eventually exceed two and stay above two for every $r>0$ by continuity.

\newpage

## Parameters in the reference design

From now on use $r=8n/\sqrt\delta$, as in (2). Then
$$
 1-\delta/64\ \le\
 b_j^2=1-\frac{(j-N/2)^2}{d^2}\le1,\qquad \max_i x_i\le2
$$
by the row sum bound. These squared entries increase to the middle and decrease thereafter. Hence the sum of absolute successive differences of $\log b_j^2$ is at most $2\ell$, where $\ell=-\log(1-\delta/64)$. Formula (5) gives
$$
 |\log m_j|\le2\ell,\qquad |\log k_j|\le3\ell<\delta/16 . \tag{9}
$$
Indeed each mass uses only disjoint pairs of successive terms in the sum of absolute differences. For the last strict bound use $-\log(1-z)\le z/(1-z)$.

## The target grid

Put
$$
 R=\frac{2048 d H L}{\delta}.
$$
For each $1\le i<n$ choose a nearest integer $a_i\in i+2\mathbb Z$ to $R x_i$. Keep $a_0=0$ and set $\widetilde x_i=a_i/R$. Each change in frequency is at most $1/R$. On the straight segment between the two lists of frequencies the gaps are at least $2/d-2/R>1/d$ and the largest frequency stays below three. Thus the target nodes remain distinct and ordered and the reconstructed chain gives exact transfer at $T=\pi R$ by (3).

It remains to show that the entire reconstruction stays within tolerance. The next two sections provide estimates that require just a minimum gap and maximum frequency along this segment.

\newpage

# 4. Comparing two projections

Assume throughout Sections 4–5 that the positive frequencies satisfy $x_{n-1}\le3$ and the consecutive gaps including the first from zero are at least $1/d$. Use $\|\cdot\|$ for the Euclidean operator norm and $\|\cdot\|_*$ for the trace norm, the sum of the singular values.

Let $E_j$ and $O_j$ be the orthogonal projections onto the following row spaces in $\mathbb R^n$ with indices $0,\ldots,n-1$,
$$
 \begin{array}{ll}
 E_j:&(\sqrt{W_i}y_i^s)_i,\qquad 0\le s<j,\\
 O_j:&(\sqrt{W_i}x_i y_i^s)_i,\qquad 0\le s<j .
 \end{array}
$$
Their Gram determinants are $F_j,G_j$. Use the zero projection when $j=0$. We claim
$$
 \|E_j-O_\ell\|_*\le \tfrac92 L+3
 \qquad\text{for } j=\ell\ \text{or }j=\ell+1
 \tag{10}
$$
whenever the corresponding determinants are used.

## Return to both signs of the frequencies

In the full $N$-dimensional spectral basis let $\Pi$ be the projection onto the first $j+\ell$ rows of $U$ from Section 2. This prefix contains $j$ even and $\ell$ odd degrees. The even rows lift from the folded space by placing the positive-index entries at both signs divided by $\sqrt2$, leaving the zero entry unchanged. The odd rows lift with opposite signs and zero entry at the origin. Consequently, writing $+$ and $-$ for the positive and negative nodes with both lists in order of increasing magnitude,
$$
 C=\Pi_{+,-}=\tfrac12(E_j-O_\ell)_{+,+}.
$$

\newpage

With $\Xi=\operatorname{diag}(\xi_i)$, the commutator $[\Xi,\Pi]$ is conjugate to that of $J$ with the diagonal projection onto the first $j+\ell$ sites. Only the single edge across this cut can contribute, so its rank is at most two. Taking the indicated block gives
$$
 \operatorname{rank}(XC+CX)\le2,\qquad X=\operatorname{diag}(x_1,\ldots,x_{n-1}).
 \tag{11}
$$
Here $X$ denotes the positive frequency matrix, used only in this estimate. Also $\|C\|\le1$ by compression.

## A trace norm estimate

For $s>0$ put $D_s=(X-sI)(X+sI)^{-1}$. Then
$$
 C-D_s C D_s=2s(X+sI)^{-1}(XC+CX)(X+sI)^{-1}
$$
has rank at most two. Take the $L$ commuting factors with $s=2^i/d$, $0\le i<L$, and call their product $D$. For each $x\in[1/d,3]$ at least one shift has $s\le x\le2s$, so its scalar factor has absolute value at most $1/3$. All factors have modulus at most one, hence $\|D\|\le1/3$.

Telescoping shows that $C-DCD$ has rank at most $2L$. Its norm need not exceed $1+1/9$. Thus
$$
 \|C\|_*\le2L(1+1/9)+\tfrac19\|C\|_* .
$$
A range projection improves the first term to $2L$, as follows.

\newpage

Let $S$ project orthogonally onto the range of $C-DCD$. Then $SC$ has rank at most $2L$ and norm at most one. Moreover $(I-S)C=(I-S)DCD$, so
$$
 \|C\|_*\le 2L+\tfrac19\|C\|_*,\qquad
 \|C\|_*\le\tfrac94 L .
$$
We used $\|ABC\|_*\le\|A\|\|B\|_*\|C\|$, which follows by applying the outer matrices to each rank-one term of a singular value expansion.

To restore the row and column indexed by zero in $E_j-O_\ell$, the omitted entries belong to $E_j$ alone. The matrix supported on this row and column is a sum of the two rank-one terms from left and right multiplication of $E_j$ by the coordinate projection at zero, minus the term from projecting on both sides. Each has trace norm at most one. Combining this with twice the bound on $C$ proves (10).

## Why the sign pairing helps

The two moment matrices arise from polynomials with weights differing by the variable $y$. At the origin that factor vanishes. A comparison by pointwise upper and lower bounds on weights alone would be singular there. The two projections in the folded space come from the same projection in the signed spectrum, where only one edge crosses the cut. The trace norm estimate involves the number of dyadic frequency scales and remains independent of the sizes of all the reconstructed entries.

\newpage

# 5. Uniform stability of physical parameters

Let the frequencies depend smoothly on a parameter, fixing $x_0=0$ and satisfying the bounds of Section 4, and set $\eta=\max_i|\dot x_i|$ where dots now denote parameter derivatives. We prove
$$
 |(\log m_i)^{\displaystyle\cdot}|,\quad
 |(\log k_j)^{\displaystyle\cdot}|
 \ \le\ 612\,d H L\,\eta \tag{12}
$$
for all existing indices, with normalization $m_1=1$.

Write
$$
 A_{is}=\frac{\dot y_i-\dot y_s}{y_i-y_s}\quad(i\ne s),\qquad
 A_{ii}=0,\qquad r_i=\sum_s A_{is}.
$$
Thus $(\log W_i)^{\displaystyle\cdot}=-r_i$. Factoring the difference of squares gives
$$
 |A_{is}|\le \frac{2\eta}{|x_i-x_s|}+\frac{2\eta}{x_i+x_s}
 \le\frac{4d\eta}{|i-s|}\quad(i\ne s).
$$
Each absolute row sum of $A$ is bounded by $B_0=8dH\eta$. Also set $z_i=2\dot x_i/x_i$ for $i>0$ and $z_0=0$, so $\sum_i|z_i|\le2dH\eta$.

For a real orthogonal projection $P$ in the folded space define
$$
 \mathcal L(P)=-\sum_i P_{ii}r_i
    +\sum_{i,s} A_{is}(P_{ii}P_{ss}-P_{is}^2).
$$
Then
$$
 \begin{aligned}
 (\log F_j)^{\displaystyle\cdot}&=\mathcal L(E_j),\\
 (\log G_j)^{\displaystyle\cdot}&=\mathcal L(O_j)+\sum_i z_i(O_j)_{ii}.
 \end{aligned}\tag{13}
$$

\newpage

## Deriving the variation formula

For either Gram determinant write $Y$ for the full row rank matrix of weighted monomials in Section 4. Cauchy–Binet expands $\det(YY^\top)$ as a sum over column subsets of size equal to the number of rows. Each term is the product of its weights times a squared Vandermonde determinant. For $G_j$, terms containing zero vanish identically and can be discarded.

Normalize the terms by their sum to give a probability law on subsets. The probabilities that $i$ occurs and that both $i,s$ occur ($i\ne s$) are respectively
$$
 P_{ii},\qquad P_{ii}P_{ss}-P_{is}^2,\qquad
 P=Y^\top(YY^\top)^{-1}Y .
$$
Indeed replace the identity between $Y$ and $Y^\top$ by $I+\operatorname{diag}(t_i)$. Dividing the new determinant by the old one gives $\det(I+\operatorname{diag}(t_i)P)$ by the identity $\det(I+AB)=\det(I+BA)$. Compare coefficients of $t_i$ and $t_it_s$ with Cauchy–Binet.

The logarithmic derivative of the original determinant is the average logarithmic derivative of the nonzero terms. A factor $W_i$ supplies $-r_i$, with $z_i$ added when the weight is $y_iW_i$. Each unordered Vandermonde pair supplies $2A_{is}$ because its difference is squared. These are exactly the ordered sums in (13). Empty determinants have derivative zero by convention.

In particular $|(\log F_1)^{\displaystyle\cdot}|\le B_0$ since the single index probabilities sum to one and no pairs occur.

\newpage

## Cancellation in the ratios

For projections $P,Q$ we have
$$
 |\mathcal L(P)-\mathcal L(Q)|\le 5 B_0 \|P-Q\|_*.
$$
Indeed $\sum_i|P_{ii}-Q_{ii}|\le\|P-Q\|_*$ by testing against diagonal signs. This bounds the first term with factor $B_0$, and the diagonal product terms with factor $2B_0$ by expanding one factor at a time. For the squares, the symmetric matrix with entries $A_{is}(P_{is}+Q_{is})$ has absolute row sums at most $2B_0$ because projection entries have absolute value at most one. Its operator norm is at most $2B_0$, so its trace pairing with $P-Q$ is bounded by $2B_0\|P-Q\|_*$. The trace pairing estimate follows directly by a singular value expansion.

Consequently, for either adjacent choice in (10),
$$
 |(\log F_j-\log G_\ell)^{\displaystyle\cdot}|
 \le 5B_0(\tfrac92 L+3)+2dH\eta .
$$
Both log parameters in (6) are sums of $\log F_1$ and two such differences up to sign. Hence the bound is at most
$$
 dH\eta\,\big(8+80(\tfrac92 L+3)+4\big)
 \le 612dHL\eta.
$$
This proves (12).

## Completion of the construction

Use the straight segment of Section 3 parametrized on $[0,1]$. We have $\eta\le1/R$. By (9) and (12) every final mass and spring constant has absolute logarithm at most
$$
 \delta/16+612\delta/2048<\delta/2.
$$
Since $\log(1+\delta)\ge\delta/(1+\delta)>\delta/2$ and $-\log(1-\delta)\ge\delta$, all are within tolerance. The exact transfer time in Section 3 proves (2).

\newpage

# 6. Finite chains at time $8\pi n$

As a separate test of the time scale we obtain
$$
 \begin{array}{c|c}
 \text{lengths}&\text{certified times}\\ \hline
 2\le n\le257&T_n(0.08)\le8\pi n\\
 n\in\{513,1024,1025\}&T_n(0.04)\le8\pi n
 \end{array}\tag{14}
$$
The data are 259 integer lists in **nodes.jsonl** with a common scale factor specified in millionths for each chain. A numerical search used (7) with $r=5n$, rounded the frequencies with $R=8n$, and estimated the scale by centering the range of masses and spring constants around one. Multiplying all masses and spring constants by the same number leaves the frequencies unchanged. The proof checks the actual lists. It does not require accuracy of the numerical search.

## A direct verifier for spectra

In **verify.py**, first check the order, origin and parity of the integers. Each list determines a unique mirror-symmetric $J$ by Section 2, with positive frequencies $a_i/(8n)$. To evaluate the inverse without large moment determinants, decompose $J$ into its reflection-even and reflection-odd blocks.

The odd block is the leading principal submatrix of size $n-1$ because its vectors vanish at the center. The even block is the leading principal submatrix of size $n$ with the last adjacent entry multiplied by $\sqrt2$, from the pair of edges meeting at the center. In the increasing spectrum of $J$ the signs of the eigenvectors under reflection alternate, starting at plus by the cofactor test since $N$ is odd. Thus the pair $\pm x_i$ belongs to the even block for $n-1-i$ even and to the odd block otherwise. Apply the same rule once at zero.

\newpage

Make two monic polynomials $p,q$ from the roots in the even and odd blocks respectively. Their degrees are $n$ and $n-1$. While $q$ has degree $j\ge1$ set
$$
 h=zq-p,\qquad c=[z^{j-1}]h,\qquad (p,q)\gets(q,h/c).
$$
By the tridiagonal determinant recurrence, $c=2b_{n-1}^2$ in the first step and $c=b_j^2$ thereafter. The quotient $h/c$ is monic of degree $j-1$. Reflect the resulting entries to complete $J$ and apply (5) with the supplied $m_1$. These are exact algebraic operations with rational input.

The implementation uses real ball arithmetic at $11n+160$ bits. It requires a strict positive lower bound for each divisor. The leading term of $h/c$ is set to one exactly by definition. The test requires every final interval to be strictly inside the allowed tolerance. Thus finite-precision enclosures certify bounds on an exact rational design. Rounding the masses and springs to the displayed digits would in general spoil transfer.

## Additional checks

The accompanying **independent.py** evaluates (6) with exact rational determinants for $2\le n\le16$. At eight lengths up to 1025 it also uses the weights of Section 2 to build orthogonal polynomials by a forward recurrence. Every parameter enclosure in that comparison overlaps the corresponding one from division. The program **algebra.py** separately tests (8), (11), the projection identity of Section 4 and the derivatives in (13) by exact matrix calculations. The six negative checks in **verify.py** include wrong parity, an invalid scale and deliberately insufficient precision.

The finite cases in (14) support testing a bounded time per mass. They give no upper bound for all lengths at either of these fixed tolerances.

\newpage

## Exact finite optimization

There is also a finite way to compute $T_n(\delta)$ for rational tolerance, although the search can be very large. Enumerate strictly increasing integer lists $0=a_0<a_1<\cdots<a_{n-1}$ with $a_i\equiv i\pmod2$. Reconstruct the masses $m$ and springs $k$ for $x_i=a_i$, $m_1=1$. They are rational by the preceding division. Put
$$
 \alpha=\frac{1-\delta}{1+\delta}.
$$
For this list all designs with $T=\pi R$ have masses $c m$ and springs $c k/R^2$ for some $c>0$, by (3)–(5) and uniqueness. Hence the list is usable exactly when
$$
 \min m\ge\alpha\max m,\qquad \min k\ge\alpha\max k .
$$
For a usable list the smallest time is specified by
$$
 R^2=\alpha\frac{\max k}{\min m}. \tag{15}
$$
Indeed $c\ge(1-\delta)/\min m$ and $R^2\ge c\max k/(1+\delta)$. Taking equality in both satisfies all remaining constraints.

Enumerate by increasing last entry $p=a_{n-1}$. For every admissible design the largest frequency is at most $2/\sqrt\alpha$ by Section 1, so $R^2\ge\alpha p^2/4$. Stop when this lower bound strictly exceeds the best value already attained. Section 5 guarantees some usable list and hence termination. In particular the infimum is attained. This last conclusion also holds for real tolerances by the same finite comparison argument, regardless of how individual comparisons are implemented.

\newpage

## Two independent searches

At $\delta=1/10$ we obtain the following exact minima and unique winning lists. The final column counts all integer lists tested through the last included value of $p$.
$$
 \begin{array}{c|c|r|r}
 n&(a_i)_{i=1}^{n-1}&(T_n/\pi)^2&\text{tested}\\ \hline
 2&1&9/22&1\\
 3&7,12&441/11&28\\
 4&9,16,21&6108291/50875&286\\
 5&7,14,19,22&14157423/111005&1001\\
 6&7,14,19,24,27&716769/4037&6188\\
 7&9,18,25,32,37,40&76686446725/193855244&134596
 \end{array}
$$
The first program **first.py** chooses the strictly increasing integers $(a_i+i)/2$ for $1\le i<n-1$ between zero and $(p+n-1)/2$, then applies the sector division. The second program **second.py** distributes $(p-n+1)/2$ extra pairs among $n-1$ gaps starting at one. It uses the spectral weights $W_i$ of $B$ from Section 2, with any common multiplier.

More precisely, let $f_j(y)$ be their monic orthogonal polynomials with squared norms $h_j$. In the tridiagonal representation of $B$ the adjacent entry at edge $j$ is $-\sqrt{h_j/h_{j-1}}$. The zero mode has components proportional to the orthonormal polynomial values at zero with alternating signs. Normalizing $m_1=1$ therefore gives
$$
 m_{j+1}=\frac{h_0 f_j(0)^2}{h_j},\qquad
 k_{j+1}=-\frac{h_0 f_j(0) f_{j+1}(0)}{h_j}.
$$
The spring identity uses the off-diagonal entry from (4). If either ratio test fails on an initial segment of the parameters, completing the list cannot repair it. Both searches use rational arithmetic throughout and give identical results.


\newpage

# 7. Related work and the remaining question

R. Vaia, [Dispersionless pulse transport in mass-spring chains](https://arxiv.org/abs/2008.01685), Sections III–V, gives the odd spacing rule, inverse reconstruction and examples with different degrees of nonuniformity. We use the same free-chain transfer setting. H. Schérer, L. Vinet and A. Zhedanov, [A classical model for perfect transfer and fractional revival based on q-Racah polynomials](https://arxiv.org/abs/2110.01042), give further spectral families.

L. Vinet and A. Zhedanov, [How to construct spin chains with perfect state transfer](https://arxiv.org/abs/1110.6474), derive the inverse weights in their equation (30). Their [Spectral surgery and high-fidelity quantum state transfer in XX chains](https://arxiv.org/abs/2412.02321) studies the tradeoff between coupling variation and fidelity for spin transfer. Here we require exact arrival and bound both sets of physical parameters in (5).

The trace norm argument uses low rank after rational transformation, a standard method for Sylvester equations. See B. Beckermann and A. Townsend, [On the singular values of matrices with displacement structure](https://arxiv.org/abs/1609.09494), Theorem 2.1. Section 4 gives an elementary bound for the specific projection needed here.

## Remaining gap

The harmonic sum in (12) comes from allowing every frequency perturbation to contribute with its worst sign. The second logarithm counts scales in the positive spectrum. The time question allows a choice of the integer list and imposes no requirement to control every possible rounding.

A positive answer needs chains for all $n$, with one bound on $T/n$ at each fixed $\delta$. A negative answer needs a single fixed $\delta$ and an unbounded sequence of optimal times per mass. A failure for just one rounding rule, or a divergence when the allowed tolerance itself tends to zero, would not suffice.

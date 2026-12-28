# Blind derivation

These notes use only the assumptions in the supplied conditions file. I have not yet opened the accompanying proof notes or code. I take a context as the orthonormal family spanning the unit state, permitting rephasing. Let \(g_i^*\psi=\sqrt{p_i}\) and \(f_i=\sqrt{p_i}g_i\). Use \(P,Q,R\) for context projections. Write \(D=2(P+Q+R)-3I-3\psi\psi^*\).

## A, B1 and B5

Delete zero-weight labels. For each \(i\in A\) the two neighbor sets have no cross edge and \(Qg_i\perp Rg_i\). Thus \(D\psi=0\) and
\[
 Dg_i=2(Q+R)g_i-g_i-3\sqrt{p_i}\psi,\qquad \|Dg_i\|^2=1-9p_i.
\]
This proves the individual cap by itself. For the degree cap, the three pieces of \(\psi\) in the two neighbor sets and their joint orthogonal complement have squared norms \(x,y,1-x-y\), and inner products with \(g_i\) of \(\sqrt{p_i},\sqrt{p_i},-\sqrt{p_i}\). All three squared norms are positive. Apply Bessel and use both the cap and its sum over the complement to get the stated ranges for ten labels.

If a context has nine labels, every one has \(p_i=1/9\), \(Dg_i=0\), and equality holds in Bessel and in the arithmetic-harmonic mean comparison. Thus \(x=y=1/3\), and \(Qg_i=\sum_{j\in N_B(i)} f_j\). Each \(j\in B\) has exactly three neighbors in A by taking its inner product with \(\sum_{i\in A}g_i=3\psi\). Also \((2Q-I)g_i=3\sqrt{p_i}\psi-2Rg_i\), giving for the centered subspace of A that \(R\) multiplies norms by \(1/2\), and likewise for Q. Consequently
\[
 g_i^*Qg_k=\delta_{ik}/4+1/12
\]
for all i,k in A. Each of its 36 distinct pairs must be covered by a B-neighbor, so B has at least 12 labels. The same holds for C. This excludes 29 or fewer labels and even excludes a size-nine context at 30.

## B2 and B7

A pair i,k missing both orders can be merged into \((f_i+f_k)/\sqrt{p_i+p_k}\), since the unions of the two sets of neighbors admit no cross edge. The state still lies in the span and a context of nine is impossible. Equal neighborhoods in both colors imply this obstruction. In the maximal tripartite triangle-free extension any missing pair of different colors has a common neighbor in the third, by the test for adding an edge. Thus each one-color neighborhood determines the other by complementation of a union. This also proves the leaf degree and forbids even one-color twins.

## B3

For \(i\in A\) and \(J\subseteq A\setminus\{i\}\) at distance at least three, \(g_j^*Dg_i=-3\sqrt{p_i p_j}\) for \(j\in J\) because there are no two-step paths. Project the sum \(\psi_J=\sum_{j\in J}f_j\) off \(\psi\) before Cauchy-Schwarz, obtaining
\[
 9p_i p(J)^2\le (1-9p_i)p(J)(1-p(J)).
\]
This establishes \(9p_i+p(J)\le 1\) including the empty-set case.

For a missing directed path i-B-C-j, form \(u=(f_i,(2Q-I)f_i,(2R-I)f_i)\) and \(v=(f_j,(2R-I)f_j,(2Q-I)f_j)\). Each triple w has equal squared norms p, and the sum of its three pairwise real inner products is \(-p\), by the absence of triangles. Between the two triples the real Gram matrix has the form
\[
 \begin{pmatrix}0&d&d\\ d&-2d&0\\ d&0&e\end{pmatrix}.
\]
This follows from self-adjoint reflections, orthogonality of i,j, and \((u_1+u_2)^*(v_1+v_2)=0\). Put \(b=(847,1017,765)\), \(a=(539,369,765)\). Since the off-diagonal entries of \(bb^T+aa^T\) coincide and \(bb^T-aa^T\) is orthogonal to the displayed matrix, direct expansion gives
\[
 2629^2(p_i+p_j)^2\le \|b\cdot(u+v)\|^2+\|a\cdot(u-v)\|^2
 = 1228250 (p_i+p_j).
\]
The first inequality projects on the state. Thus the sum is strictly below \(8/45\).

## B4

If x has only y as neighbor in B, then \(g_x^*g_y=\sqrt{p_x/p_y}\) and \(g_x^*Rg_y=0\). Hence \(g_x^*Dg_y=(1-3p_y)\sqrt{p_x/p_y}\). Project \(g_x\) off the state before applying Cauchy-Schwarz. This gives
\[
 p_x(1-5p_y)\le p_y(1-9p_y).
\]
The maximum is \(1/25\), attained by the rational function at \(1/15\), as the difference has numerator \((1-15p_y)^2\) over \(25(1-5p_y)\). Concavity follows by two differentiations. Two leaves in one context would allow mass at most \(2/25+8/9<1\).

## B6, initial attempt

Suppose \(X\subset A\) has size s with only k neighbors in B, so the non-neighbor set \(U\) has size \(10-k\) and \(X\perp U\). Write \(\alpha=p(X),\beta=p(U),\delta=1-\alpha-\beta\ge 0\). Then \(\alpha\ge(s-1)/9,\beta\ge(9-k)/9\). If \(k\le s-1\), equality is forced, including \(\delta=0\). In A every label outside X now has zero D image, hence \(D\psi_X=0\). But \(\psi_X=\psi-\psi_U\) belongs to B. On the nonzero centered part h of \(\psi_X\), we have \(Dh=h+2Rh\), impossible. For s=1 and 9, nonempty neighborhoods and the same argument suffice.

For k=s, it is enough to treat \(s=2,3,4,5\) by swapping X and U. Let \(h=(\psi_X-\alpha\psi)/\sqrt{\alpha(1-\alpha)}\) and \(l=(\beta\psi-\psi_U)/\sqrt{\beta(1-\beta)}\). Then \(c=h^*l=\sqrt{\alpha\beta/(\alpha\beta+\delta)}\). Since \(Dh=2Qh+(2R-I)h\), its norm is at least \(2c-1\), and likewise for l. The trace of \(D^2\) over X and its complement controls its quadratic form on their normalized sums. Thus for \(r=(2c-1)_+^2\)
\[
 s-9\alpha\ge(1-\alpha)r,\quad 9\alpha-(s-1)\ge\alpha r
\]
and analogously for \((10-s,\beta)\). In particular \(1-9\delta\ge (1-\delta)r\). These bounds are strong for \(s=4,5\) but do not alone suffice for all s. For \(s=2\) avoiding twins forces one leaf and one degree-two vertex. For \(s=3\), only the incidence triangle on three pairs or a leaf or a universal row can occur. I have not yet closed these cases independently.

## Correction after checking the identities

The displayed cross block in the initial B3 notes must be read as the **symmetric part** of the real cross Gram matrix. Its two raw entries at (1,2) and (2,1) are respectively twice the real parts of \(f_i^*R f_j\) and \(f_i^*Q f_j\), so equality of those entries does not follow. Only their average is used in the two squares. The formal coefficient check in `audit_inputs.py` imposes no such equality. The complete proof in `inputs.md` makes the symmetrization explicit.

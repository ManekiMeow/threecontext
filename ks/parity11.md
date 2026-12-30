# Eleven labels are impossible in all dimensions

**Theorem (computer-assisted).** Suppose $V$ is a set of unit rays in
$\mathbb C^d$, $d>0$, with rank-one projections satisfying
$\sum_{v\in V} P_v=4I$. There is no family of eleven orthonormal bases
contained in $V$ such that every ray occurs in an odd number of them.
The proof also applies to higher-rank orthogonal projections with
each basis replaced by a resolution of the identity.

In particular, for a parity proof on the union of four disjoint bases,
take the symmetric difference with the four covering bases. The resulting
family has odd size and every ray has odd multiplicity. Together with
the [bounds through nine labels](parity_bounds.md), the theorem raises
the minimum size of this family to **thirteen in every dimension**.
If the original proof includes the four covers, it therefore needs at
least seventeen bases in all. This concerns parity proofs only.

The [analytic omission bound](parity_omissions.md) gives an independent
proof and constrains [thirteen labels](parity13_singletons.md) as well.

## Reduction to triple and quintuple classes

Number the eleven bases by labels. For a ray $v$ let $m(v)$ count its
labels. Subtract the cover identity from the sum of the label resolutions
and divide by two to give
$$
  \sum_v w_v P_v=\tfrac72 I,\qquad w_v=(m(v)-1)/2.
$$
Thus the nonnegative integer $w_v$ is at most three. Distinct rays
that share a label are orthogonal.

If two distinct positive-weight rays $v,u$ have nonzero product
$P_vP_u$, there must be a third positive-weight ray with nonzero
products with both. Otherwise sandwiching the identity between
$P_v$ and $P_u$ gives $(7/2-w_v-w_u)P_vP_u=0$, which is impossible.
Every positive-weight ray has a positive-weight neighbour, by the
diagonal version of this argument. Hence weight three cannot occur,
as a triangle through such a ray would need $7+3+3>11$ labels.
For the same reason two rays of weight two are orthogonal, since
$5+5+3>11$.

The only multiplicities left are one, three and five. Let $X_A$ be
the sum of the projections whose label set is exactly $A$, for every
three- or five-subset $A$ of the eleven labels. Empty classes give
zero projections. These classes satisfy the relations
$$
\begin{aligned}
 X_A^*=X_A=X_A^2,\qquad &
 X_A X_B=0\quad\text{if }A\ne B\text{ and }
 (A\cap B\ne\varnothing\text{ or }|A|=|B|=5),\\
 & 2\sum_{|B|=3}X_B+4\sum_{|A|=5}X_A=7I. \tag{1}
\end{aligned}
$$
In particular $Q=\sum_{|A|=5} X_A$ is a projection. The sum of the
singleton projections is
$$
 S=4I-\sum_{|B|=3}X_B-Q=\tfrac12 I+Q.
$$
As $S$ is invertible, the singleton ranges span the space. The sum
of their ranks is therefore at least $d$. Taking the trace gives
$$
 2\operatorname{tr}(Q)-d\ge0. \tag{2}
$$

The rest of the proof uses only (1) and (2). In particular there is no
assumption about which classes occur, the ranks of the nonzero classes,
or how their rays are distributed among the four covers.

## Averaged moments

For a word $w=(A_1,\ldots,A_m)$ let $X_w=X_{A_1}\cdots X_{A_m}$,
with $X_\varnothing=I$ for the empty word. Use the real moments
$$
 t_w=\frac{1}{11!}\sum_{\pi\in S_{11}}
       \operatorname{Re}\operatorname{tr}(X_{\pi w}).
$$
Averaging relabels the indices in valid equations and inequalities.
No symmetry of the projections is required. The empty moment equals
$d$. A moment is unchanged by cyclic permutation or reversal. On a
circle, consecutive repeated classes collapse and consecutive
orthogonal classes give zero. After reduction, words are identified
up to relabelling by the multiset of the eleven membership columns.
A column records precisely the positions where its label occurs.
Equality of the multisets yields a permutation by matching columns,
including empty ones.

For each open word $w$ of length at most four we have
$$
 \sum_{|A|\in\{3,5\}} (|A|-1)t_{wA}=7t_w. \tag{3}
$$
Use words without equal or orthogonal successive classes. The endpoints
are unrestricted, since a new class is to be inserted between them.
There are $1,2,3,20,196$ open words up to permutations of the labels,
for lengths zero through four respectively. Equations (3) have rank
91 on 119 moments.

## Nonnegative tests

Use two fixed roots, of sizes $k=3$ and $k=5$. In each case let $A$
be the first $k$ labels, and divide the remaining labels into the next
three and the rest. The resulting three blocks have sizes $(3,3,5)$
or $(5,3,3)$. Take the empty word and words of lengths one and two
that can follow the root without an equal or orthogonal adjacent pair.
Group them by the counts in each block for each successive class,
in lexicographic order, the empty word first. Each group is one orbit
under permutations within the three blocks, since two successive
classes are disjoint. There are 87 groups at $k=3$ and 45 at $k=5$.

For an integer vector $v$ on the groups $\mathcal O_i$, put
$$
 Y_\pi(v)=\sum_i v_i\sum_{w\in\mathcal O_i}X_{\pi w}.
$$
This gives the nonnegative test
$$
 \frac1{11!}\sum_\pi\operatorname{tr}
       (Y_\pi(v)^*X_{\pi A}Y_\pi(v))
 =\sum_{i,j}v_i v_j
   \sum_{w\in\mathcal O_i,\,z\in\mathcal O_j} t_{w^* A z}. \tag{4}
$$
Here $w^*$ reverses a word. The left side averages squared
Hilbert–Schmidt norms. For a given pair of groups the checker takes
one representative $w$ and multiplies the inner sum by
$|\mathcal O_i|$. The value is independent of the representative by
the permutations fixing each block. All words have length at most five.

## Exact contradiction

Each line of [the certificate](parity11.txt) gives $k$ followed by
one vector $v$ in (4). The [checker](parity11.py) expands the 27
lines and adds (2), which in averaged coordinates is
$924t_{(A)}-t_\varnothing\ge0$ for any five-subset $A$.
Writing $E$ for the rows of (3) moved to the left and $T$ for these
28 tests, it solves
$$
 E^\top a+T^\top b=-e_\varnothing.
$$
Integer elimination and rational back substitution give $b>0$
entrywise. The checker verifies the identity again by direct substitution.
Thus $0\le b^\top Tt=-d$, a contradiction. $\square$

Run the checker from the repository root with standard Python and
assertions enabled.

    python ks/parity11.py

The [optional search](parity11_search.py) uses NumPy and SciPy.
It fixes the empty moment to one, parametrizes the nullspace of (3),
and alternates a linear program with cuts from negative eigenvectors
of the two Gram matrices in (4). Rounding a vector to integers
still gives a valid test. The final linear program selects the tests
used in a certificate. Different numerical runs can select different
vectors. Only the exact check establishes the result.

    python ks/parity11_search.py fresh-output-file.txt

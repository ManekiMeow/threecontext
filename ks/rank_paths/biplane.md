# A rank-one path table whose positive support cannot be realized

**Proposition.** There are four disjoint covers of size 22 and a
[shared path table](../shared/unital.md#the-implication-being-tested)
with the following properties.

* Every opposite repeat factors. Every vertex path matrix has real rank at most **one**.
* All tests with incomplete cliques hold, including pairs of remainders.
* Each allowed pair has probability strictly between zero and one.
* No four complex orthonormal bases have exactly that contact graph, even if all nonzero probabilities are allowed to change.

The graph is colourable. A realization respecting the prescribed zeros
can use additional zeros. The proposition concerns the stricter problem
of recovering the **positive support**.

## The biplane

First take two bases $A_i,B_j$ indexed by $\mathbb Z/11$. The allowed
cross pairs have $j-i\in S=\{1,3,4,5,9\}$. This is a symmetric
$2$-$(11,5,2)$ design. Any two rows have exactly two common columns,
and conversely.

Suppose a complex unitary matrix has precisely that support. Write
$z_{ij}$ for the unit phase of an allowed entry. Each pair of rows
$i,k$ has two common columns $j,l$. Orthogonality of those rows implies
$$
 z_{ij}\overline z_{kj}z_{kl}\overline z_{il}=-1.
$$
Orient the rectangle $(i,k,j,l)=(0,1,4,5)$ and transport it by
$t\mapsto a+bt$ with $a\in\mathbb Z/11$ and $b\in S$. This gives
each of the 55 rectangles exactly once, since $S$ contains exactly
one of each pair of opposite nonzero residues. The group is transitive
on incident row-column pairs, so every phase appears equally often
conjugated and unconjugated. Multiplication gives $1=(-1)^{55}$.
This argument uses no assumption on the magnitudes.

## The formal table

Set $\tau(I)=11$ and $\tau(P_x)=1$. Reduce consecutive repeats
cyclically and set words containing consecutive prescribed zeros
to zero. Every remaining nonconstant word is an alternating pair
or a four-letter word. Give contacts pair moment $1/5$, alternating
words with an opposite repeat $1/25$, and genuine rectangles $-1/25$.

For a pair of different rows the only nonzero middle vectors come
from the two common columns. Their values $1/5,-1/5$ give exactly
the required real Gram matrix. The same holds for two columns.
At a contacting row and column only the endpoints and identity are
nonzero middle vectors, all with the same value $1/\sqrt5$.
Noncontacting row-column pairs give the zero matrix. Repeated
endpoints give the outer product of the pair moments.

The [integer check](biplane.py) verifies the full-basis identities
and the rest of the positivity conditions. It enumerates maximal
orthogonal cliques by choosing their rows, adding all possible columns
and checking maximality on the row side. Of the 134 maximal cliques
only the two given bases have size 11. For any clique $C$ extend it
to a maximal one $D$. Then
$$
 R_C=R_D+\sum_{v\in D\setminus C}P_v.
$$
This reduces all endpoints to 22 vertices and 134 maximal-clique
remainders. The two endpoints may be interchanged by reversal and
cyclicity. All $156\cdot157/2=12246$ matrices pass exact elimination
by integer Schur complements. The middle identity is redundant by
the first basis relation.

## Four distinct covers

Let $E,F,G$ be real orthonormal bases of the plane obtained from
the directions $(1,0),(1,1),(1,2)$ and their perpendiculars.
Every two different bases have all cross overlaps nonzero. Use
$$
 A\otimes E,\quad B\otimes E,\quad A\otimes F,\quad B\otimes G.
$$
Define the moment of each word by multiplying the biplane moment of
its first letters by the true trace of its second letters. Declare
orthogonality exactly at distinct pairs with zero pair probability.
Every other pair has probability strictly between zero and one.
The opposite repeats factor. At any pair of vertex endpoints the
matrix is an entrywise product of two real positive semidefinite
matrices of rank at most one, with indices pulled back to the product
letters. This proves the claimed rank and positivity.

For an arbitrary clique $C$ let $J$ be the set of its first labels
occurring with $F$ or $G$. For each $e\in E$ let $I_e$ be the set
of first labels occurring with $e$. Then $J$ and $I_e$ are disjoint
and form a biplane clique together. For $x\in J$ write $C_x$ for the
second letters accompanying $x$ outside $E$. Each such set lies in
one plane basis. Under the product moment substitutions we have
$$
 R_C=\sum_{e\in E} R_{J\cup I_e}\otimes P_e
     +\sum_{x\in J}P_x\otimes R_{C_x}.
$$
Indeed, the sum of the two projections for $E$ is the identity.
At both endpoints this decomposition gives sums of entrywise products
of positive semidefinite path matrices, proving all remainder tests.
If $|C|=22$, the nonnegative traces of the summands must all vanish.
Each factor that is a remainder then vanishes by a full basis identity
in its own table. Thus the product table has all required full-clique
identities.

If genuine bases had this support, the change-of-basis matrix for the
first two covers would split into two unitary blocks, each with the
impossible biplane support. Allowing extra zeros gives a realization by
replacing the biplane with the matching $j=i+1$. The same matching
gives a colouring. Choose the matched labels $i,i+1$ on the two
sides, the same $e$ in both $E$ covers and any second labels in $F,G$.
For a full clique, $J\cup I_e$ is a full biplane basis and every
$C_x$ is a full plane basis. Hence one of the chosen vertices meets it.

## The joint Gram test also passes

Even requiring positivity of the real Gram matrix of **all ordered
words of length at most two** does not eliminate this table. It
suffices to check this on the underlying biplane. The joint matrix
for the product is the entrywise product of the two pulled-back
matrices, since a word maps to the corresponding word in each factor.

In the biplane use the full-basis identities to express all shorter
words as combinations of ordered cross pairs. The zero pairs give
zero rows. On the 55 incidences in orders $AB,BA$ the joint matrix,
multiplied by 25, is
$$
 \begin{pmatrix}5I&W\\ W&5I\end{pmatrix}.
$$
Here $W$ has entry $+1$ for pairs of incidences sharing a row or
column, including the diagonal, $-1$ for opposite corners of a
rectangle, and zero otherwise. For any one row its incidence
indicator is a $5$-eigenvector. Indeed off that row a contribution
from a common column cancels with the opposite corner of the unique
rectangle. Column indicators work the same way. On their joint
orthogonal complement $W=-I-D$, where $D$ is the adjacency matrix
joining opposite corners. Every incidence is in four rectangles,
so $\|D\|\le4$. Hence $\|W\|\le 5$, proving the joint test.

## No higher-rank projections reproduce the table

Suppose projections of common rank $r$ in dimension $22r$ reproduced
the moments, with trace normalized by $r$. Restrict to a common
$E$ coordinate of the first two covers. Their subspaces for this
coordinate coincide by orthogonality to the opposite coordinate, so
we have two resolutions in dimension $11r$. For incident $i,j$, the
compression $P_{A_i}P_{B_j}P_{A_i}$ on the first range has mean
eigenvalue $1/5$ and mean square $1/25$. It equals $I_r/5$. Hence
the change of basis is a block unitary with nonzero blocks
$U_{ij}/\sqrt5$ for unitaries $U_{ij}$.

Pass to the projective unitary group, writing square brackets for
classes modulo scalar phases. Orthogonality of two block rows forces
$$
 T_{ik}=[U_{ij}U_{kj}^*]
$$
to be independent of the chosen common column $j$, because the two
products before quotienting are negatives. For three rows having a
common column, $T_{ik}T_{kh}=T_{ih}$. In fact this holds for every
triple of distinct rows. If none of the columns contains all three,
each pair can be extended to a triple sharing a column by six of the
other eight rows. Its two common columns each provide three such
rows, with no overlap. Thus some fourth row works for all three
pairs, and composing the three identities through it gives the claim.

Taking one reference row now gives $T_{ik}=V_iV_k^{-1}$ in the
projective unitary group. Therefore $[U_{ij}]=V_i W_j$ on all
incidences, for classes $W_j$ depending only on the column. Choose
unitary representatives and remove them by block row and column
operations. All remaining blocks are scalar multiples of the
identity, contradicting the 55-rectangle argument.

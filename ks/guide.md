# The dimension gap for four covering bases

**A four-cover Kochen–Specker set needs dimension at least ten.**
This is a computer-assisted lower bound over the complex numbers.
When no pairwise nonorthogonal transversal exists, the bound rises
to 21. Real examples exist in [dimension 64](four64/README.md) on Route A
and [dimension 192](four64/route_b.md) on Route B. The minimum dimension
remains open.

## The dimension question

Let $G$ prescribe orthogonality on four disjoint cliques of size $d$.
An allowed contact is a pair of different vertices with no prescribed
edge. A transversal picks one vertex from each cover with all six
contacts allowed. A colouring is a transversal meeting **every**
$d$-clique. We call such cliques other than the covers internal bases
when talking about an actual realization.

There are two ways to be uncolourable. On **Route A** there is no
transversal. On **Route B** transversals exist but every one misses
an internal basis. The key distinction is the number of bases one
has to consider simultaneously.

Write $\xi_{\mathbb C}(G)$ for the smallest dimension of a unit-vector
assignment respecting the prescribed zeros. Additional zeros are allowed.
The proposed covers give two inequalities in opposite directions.

* The vectors within any one cover are orthogonal, so $\xi_{\mathbb C}(G)\ge d$.
* A KS realization using these cliques as complete measurements needs
  exactly $d$ dimensions. Hence it requires $\xi_{\mathbb C}(G)\le d$.

The [real examples](four64/README.md) disprove the conjecture that
every uncolourable four-cover graph has $\xi_{\mathbb C}(G)>d$.
In fact equality makes all prescribed $d$-cliques complete. Any colouring
of the resulting rays would pull back to a graph colouring, even with
extra zeros or repeated labels. Conversely a four-cover KS set would
give an uncolourable graph at equality. The reduction to disjoint
covers is in §5.1 of the project results.

For an exact orthogonality graph there is also a cover-independent
[upper bound](dimension_bounds.md). If $S$ is independent in $G$,
some basis must avoid $S$, or $S$ is a colouring. Thus the KS
dimension is at most $\min_S\omega(G-S)$. Extra zeros may increase
that quantity. With four specified covers the dimension is already
fixed, so the useful task is to raise the lower bound.

## How the examples guide the lower bound

| Graph | Required by the covers | Required by orthogonality | Status |
|---|---:|---:|---|
| Shrikhande construction | 4 | 6 | Exact |
| Historical SAT skeleton | 6 | 8 | Exact |
| First blocked-transversal example | 8 | 10 | Exact |
| Second blocked-transversal example | 16 | 18 | Exact |
| Index-four pattern at 97 | 97 | at least 113 | Lower bound |

In the two Route B examples, even fairly strong graph tests admit
the proposed dimension. [Linear inequalities on overlaps](pair_cover.md)
already give $190/21$ and $196/11$, respectively. Rounding up gives
10 and 18, and [explicit constructions](orthogonal_rank.md) attain
these values. In these larger spaces the original covers are incomplete.

Size 97 explains why information shared between different rays matters.
One can satisfy every full-clique test in the separate neighbourhood
models. A single assignment must also agree on products of projections
when viewed from different roots.

For projections $P_v$ of common rank $r$ in dimension $D$, put
$R_C=I-\sum_{v\in C}P_v$ for each clique $C$. Its rank is
$D-r|C|$. It measures exactly how much of the space that proposed
measurement leaves out. If $Q,R$ are projections, the operators
$Q P_i R$ have the real Gram matrix
$$
 M=\big[\operatorname{Re}\operatorname{tr}(Q P_i R P_j)/r\big]_{i,j}
 \succeq 0.
$$
Use the same variable
for equal trace products across all these matrices, including matrices
with endpoints $R_C$. At size 97 the [integer certificate](dimension_paths.md)
gives $D/r\ge112.38$. This excludes 97 and proves the ray bound of 113.
It gives no construction in dimension 113.

## Can shared products settle both routes?

Fix a contacting pair. Give the bases it still needs to hit a
probability distribution. For any compatible choice of at most two
more common neighbours, measure the probability of hitting a sampled
basis. The best possible probability $\lambda$ bounds a
[weighted sum of path matrices](shared_paths.md) at every root.
On either route each pair admits weights with $\lambda<1$.
**All those strict bounds can hold simultaneously.** The
[shared path counterexamples](shared/README.md) give one table per graph
at full cover dimension, with all clique remainders tested in pairs.
The minimum scores are $1/2$ on the first family and at most $2/3$
on the second. The first table violates an exact identity for rays.
The actual examples pass these tests.

There is a [limit to scalar tests](cycle_cancellation.md).
Even in a system where every contact transversal is a colouring,
the complex cyclic four-projector sums can vanish in every order
after fixing any three rays and summing over the last one.
The matrix counterexamples above address the stronger question
left by that cancellation.

## What rules out dimension nine

A short list of internal bases that no transversal hits simultaneously
is a useful way to describe a Route B obstruction. Choose a list
of **minimum length** among all possible lists. Its rows are called
blockers. In dimension nine [any five can be hit](hit/five.md), so a
counterexample would require at least six.

Here is a reusable reduction. In three rows let $T,D_2,S$ denote the
rays occurring three, two or one times, and also the sums of their
projectors. All rays in $T\cup D_2$ are pairwise orthogonal since any
two share a row. If there are $d$ of them, then
$$
 2(T+D_2)+(T+S)=3I
$$
makes $T\cup S$ another basis. A transversal meeting these two new
bases hits all three old ones, by the same identity on incidence rows.
This would shorten the list. Thus at most $d-1$ rays are repeated in
each triple. For lists of length at most eight, the
[stronger limit](hit/line.md) is $d-2$.

The [dimension-nine proof](nine.md) combines this reduction with
support constraints, projector identities and exhaustive enumeration.
For example, of 915,148 six-row candidates in the branch with
crossing complementary triples, 338 survive the preliminary conditions
and 79 require the final contact search. None survives that search.
Separate arguments cover the other branches and all longer lists.
The [dimension-eight proof](eight.md) and its prerequisites handle the
smaller dimensions.

## A test that does not depend on dimension

Fix one vertex. Suppose no transversal through it meets $k$ specified
further cliques simultaneously. Count all allowed neighbours across
the three other covers. The following are **necessary** counts in
dimension $D=dr$. The last column gives a lower bound on
$\delta=D/r-d$ if the count falls below the stated minimum.

| Further cliques $k$ | Neighbours needed | Penalty below that count |
|---:|---:|---:|
| 1 | 24 | $\delta>1/2308$ |
| 2 | 19 | $\delta>1/1697$ |
| 3 | 16 | $\delta>1/154$ |
| 4 | 12 | $\delta\ge1/7$ |

The [degree proof](hit/degree.md) bounds only traces involving the
root or an active group of neighbours, so the estimate does not grow
with the ambient dimension. For example, a ray seeing five rays in
each of the other covers can hit any three further bases. The
[degree-fifteen proof](hit5/README.md) shows that failure would need
at least four neighbours belonging to two or more of those bases,
while each cover allows at most one.

An additional [short-support test](support35/README.md) says that
at most three contacts in just one cover suffice to hit **any five**
specified bases through that ray. The transversal can depend on the
chosen list. Having one for every short list does not supply a single
colouring for all bases.

## The two next cases

**Route B, dimension ten.** The minimum number of contacts from a ray
into another cover must be [four or five](ten_six.md). At least six
independent additional basis rows are needed and the forty rank-one
projectors span at most 31 real dimensions. With precisely six blockers
in a shortest list, there are two contacting rays whose three labels
each [partition the six](hit/complement/triple10.md). The unions of
the corresponding triples of bases must [share at least five rays](hit/mixed.md).
A natural next enumeration starts with these five shared rays. Longer
lists need separate treatment. The [five-row result in dimension
eleven](hit/eleven/five.md) also requires six or more independent
blockers there.

**Route A, dimension 21.** The neighbourhood of any ray is a
three-context GHZ paradox. The [cross-basis count](density/README.md)
strengthens the [triangle count](triangle_count.md) by requiring at least
three rays with only 31 or 32 neighbours each. The four-cover overlap cap
leaves just the sizes $(10,10,11)$, $(10,10,12)$ and $(10,11,11)$.
The three-context minimality work therefore has a direct application
here. Excluding these three shapes under the additional overlap
restriction would already push this route to dimension 22.

## Verification and scope

The [research index](findings.md) collects the supporting results.
Run the following from the source archive or the repository root.
The first command checks the two sharp Route B calculations. The
second checks the bound at 97 and nine other patterns. The last
includes the full finite searches and takes substantially longer.

~~~sh
python3 ks/route_b_exact.py
python3 ks/dimension_paths.py
bash ks/check_dimension.sh
~~~

The full run uses Bash, GNU C++20, xz and Python 3 with NumPy and
SymPy. Keep Python assertions enabled. Numerical optimizers are used
to find certificates. Verification uses the stored integers. The
mathematical reductions, the translation to constraints and the
coverage of the enumerations remain subjects for human review.

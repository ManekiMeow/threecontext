# Bounding quantum dimension by sharing projector products

The [weighted neighbourhood bound](dimension_bounds.md) lets different
roots use separate local models. At size 97, every root has a model
saturating **every** full clique. The simultaneous test below nevertheless
requires dimension **at least 113** for rays. It keeps track of how
two paths between the same endpoints can interfere, and of how much
space each proposed basis leaves unused.

The test works on any finite graph. The table uses symmetry to make it
practical on the ten index-four examples of [§5.7](../RESULTS.md). The
bounds were rounded **down** to hundredths before taking the integer
ceiling. Extra orthogonalities, repeated labels on nonadjacent vertices
and complex entries are allowed throughout.

| Pattern | Required KS dimension for the four given covers | Certified lower bound on $D/r$ | Dimension for rays is at least |
|---|---:|---:|---:|
| p97 | 97 | 112.38 | **113** |
| p137 | 137 | 152.52 | **153** |
| p157 | 157 | 175.37 | **176** |
| p173 | 173 | 191.78 | **192** |
| p193a | 193 | 214.91 | **215** |
| p193b | 193 | 216.76 | **217** |
| p281 | 281 | 325.07 | **326** |
| p337 | 337 | 389.99 | **390** |
| p353 | 353 | 410.51 | **411** |
| p457 | 457 | 482.13 | **483** |

Here p137 is the [candidate](cayley4_candidate_p137.json). The
[other size-137 graph](unrealizable_p137.json) has a different support
pattern. The table gives lower bounds. The exact minima remain open.

The [shared path counterexamples](shared/README.md) show that the
test below can attain the cover size on uncolourable graphs, even with
all cliques included. These examples leave the bounds in this table
unchanged.

## A graph-only test at arbitrary dimension

Write $G$ for prescribed orthogonality and $H$ for its complement, the
allowed contacts. Take orthogonal projections $P_v$ of rank $r$ in
dimension $D$ with $P_vP_w=0$ on $G$-edges. Put
$\tau=\operatorname{tr}/r$, $t=D/r$. For any clique $C$ of $G$ write
$$
 S_C=\sum_{v\in C}P_v,\qquad R_C=I-S_C .
$$
Both are projections. The missing space has normalized dimension
$\tau(R_C)=t-|C|$. In particular these definitions continue to hold
if a proposed basis spans only part of the ambient space.

For any endpoints $Q,R$ chosen from $I,P_v,R_C$, take self-adjoint
middle factors $W_i$ in the real span of $I$ and the $P_v$. Then
$$
 \boxed{ M_{Q,R}[i,j]=\operatorname{Re}\tau(QW_i R W_j)
              \quad\text{is positive semidefinite}. }
$$
This is the real Hilbert–Schmidt Gram matrix of $QW_iR$.
For example at endpoints $P_x,P_z$, use the identity and the projectors
of the common $H$-neighbours. The diagonal records the squared norms of
$P_xP_vP_z$, while the off-diagonal entries compare different choices
of $v$. With the unused part of a clique as second endpoint one gets
$$
 M_{P_x,R_C}=M_{P_x,I}-\sum_{z\in C} M_{P_x,P_z}
$$
on the same middle factors. This constrains the sum of those path
contributions. In dimension $|C|r$ it is an equality to zero.

Expand all matrices using **one variable per real trace of a word**.
Cyclic shifts and reversals agree, consecutive repetitions collapse
also across the last and first letters, and a forbidden consecutive
pair gives zero. The empty word gives $t$, a singleton gives one.
Traces with two letters are nonnegative, as are four-letter traces
with opposite letters equal, since
$\operatorname{tr}(P_x P_y P_x P_z)=\|P_yP_xP_z\|_{\rm HS}^2$.
All the remaining nonconstant words of length two through four have
absolute value at most one by the trace norm bound for a rank-at-most-$r$
contraction.

Minimize $t$ with these affine positive semidefinite constraints.
Every genuine assignment gives a feasible point. The optimum is
therefore a lower bound. Restricting the matrices, their middle lists,
or the family of cliques also gives valid lower bounds.

With at most one nonidentity endpoint this uses words of length at
most three. It includes the local Gram inequalities behind the
[weighted bounds](dimension_bounds.md) and the [sharp Route B
calculations](orthogonal_rank.md). Indeed the matrix for $P_x,I$
is the average local Gram on an orthonormal basis of the range of $P_x$,
and taking $R_F$ as the middle factor with endpoints $R_C,I$ gives
$\tau(R_C R_F)$ since $R_F^2=R_F$. Its expansion is
$\tau(R_C R_F)=\tau(R_C)-\sum_{v\in F}\tau(R_C P_v)$.
With two nonidentity endpoints one can compare paths using four letters.

## The ten certificates

The [checker](dimension_paths.py) reconstructs the graphs with the
[same affine actions](multiplier_cycles.py) as the earlier
[four-projector tests](multiplier_moments.md). Let $p$ be a cover size
and $h=(p-1)/4$. Write $[w]$ for $h$ times the average real normalized
trace of the word $w$, using translations, subgroup multipliers and the
checked combinations of multipliers and cover permutations. Averaging
is applied to valid inequalities. The projections need no symmetry.

A singleton now has value $h$. For an allowed pair $x,y$ the average
over the subgroup fixing $x$ takes $y$ through $h$ mutually orthogonal
outcomes. Bessel gives $0\le[xy]\le1$. For a four-letter word split
it into two consecutive pairs and use Hilbert–Schmidt Cauchy–Schwarz
on the averaged inner product. The squared norms are pair moments,
so the bound is one. For three letters repeat the middle projector and
use the same argument.

Use $t=p(1+\delta)$. The certificates take the following submatrices,
up to the checked symmetries.

1. For two ray endpoints take common neighbours, also including $I$
   when the endpoints are equal or allowed. For one ray endpoint $x$
   and one unused projection $R_j$ take neighbours of $x$ outside
   cover $j$, also including $I$ if $x$ is outside that cover.
2. For $R_i,R_j$ take $I$ and whole-cover sums $S_k$ for $k$ different
   from the two indices. Divide this block by $p$. Its first diagonal
   entry is $h\delta$ if $i=j$. Otherwise, with $x$ fixed in cover $i$,
   it is
   $$
     h(\delta-1)+\sum_{z\in j,\ z\sim_H x}[xz].
   $$
   This follows by expanding the two unused projections. For the other
   entries, translation fixes one middle coordinate. If there is a second
   middle coordinate, multiplication groups the nonzero differences into
   orbits of size $h$.
3. Include the scalar nonnegativity tests above.

Some matrices are invariant under a simultaneous cyclic shift of
several lists of vertices. For a test vector the coefficient at shift
$s$ between lists $i,j$ is the integer correlation
$\sum_\ell v_{i,\ell}v_{j,\ell+s}$. This evaluates the quadratic form
directly. The optional search uses Fourier matrices and lifts the
resulting test vectors back to the original lists **before** rounding.

Each line of the [stored data](pathdata) gives a zero-based block number
and one integer vector. Summing their quadratic forms gives
$$
 0\le A\delta+B+\sum_w c_w[w]
 \le A\delta+B+\sum_w |c_w| .
$$
The checker verifies $A>0$ and reports the rational bound
$$
 \frac Dr\ge p\left(1+\frac{-B-\sum_w|c_w|}{A}\right).
$$
All arithmetic in the replay is integral or rational. No inference
uses an optimizer status or an eigenvalue tolerance.

## Reproduction and reuse

From the repository root, use standard Python with assertions enabled.
The first command checks all ten files. The second runs one example.

~~~sh
python3 ks/dimension_paths.py
python3 ks/dimension_paths.py p97
~~~

For an arbitrary graph supply the allowed-neighbour sets and a list
of orthogonal cliques. The following example, run from the ks directory,
uses the first Route B graph and some of its internal bases.
The [optional search](dimension_paths_search.py) requires NumPy, SciPy
and SCS. Its first output is the exact bound from replaying the rounded
tests. Order three is faster. Order four adds both nonidentity endpoints.

~~~python
from dimension_bounds import mixed_parameters
from dimension_paths import Explicit, check
from dimension_paths_search import search
from route_b_examples import graph8

adj, covers = graph8()
_, _, chosen = mixed_parameters(8)
cliques = covers + [set(C) for _, C in chosen if set(C) not in covers]
model = Explicit(adj, cliques, order=3)
lower, tests = search(model)
assert lower == check(list(model.build()), tests, model.p)
print(lower)
~~~

The explicit model enumerates matrices directly and is intended for small
graphs. The affine search can regenerate an example from the repository root.

~~~sh
python3 ks/dimension_paths_search.py p97 fresh-file.txt.xz
~~~

Different runs may give different valid test vectors. A lower bound above
the proposed basis size certifies a dimension gap. Failure to obtain a
gap gives no realization and no general existence conclusion.

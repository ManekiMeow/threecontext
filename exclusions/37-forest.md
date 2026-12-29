# The neighbourhoods of the degree-two rows

**Theorem 3.93o (integer certificates).** Fix a direction C to B
between two positive ten-event contexts in a three-context GHZ
realization. Use the actual support or any triangle-free extension.
For each row of C with exactly two B-neighbours, draw an edge
between its two neighbours on the ten vertices of B.

* The resulting graph is a **simple forest**. Each component has
  at most three edges and the forest has at most five edges.
* With five edges the only possibilities left by this test are
  a three-edge path and two isolated edges, two two-edge paths
  and an isolated edge, or a two-edge path and three isolated edges.
  The list gives necessary conditions only.
* If some row sees just one column, there are at most three
  degree-two rows. Their neighbour pairs are disjoint from each
  other and from the singleton.

The third context A may have arbitrary size. The result holds over
ℝ and ℂ in every dimension. In particular at least five rows see
at least three columns in **each fixed direction**. Their identities
may depend on the direction.

## 1. The certificate for a set of rows

Select m rows I and list **all** their neighbours J. Each row
specifies either an edge or a singleton on J. As in the
[proof for tight triples](35-three-hall.md), use state-weighted
vectors f with sum ψ in each context and take [v,w]=9 Re ⟨v,w⟩,
|v|²=[v,v], t_i=|f_i|². Write P=Π_A. For every listed vertex set
P_i=P f_i, and put T_i=Π_B f_i on rows and T_i=Π_C f_i on columns.
Let G be the Gram matrix of

    ψ, (f_i,P_i,T_i)_{i in I then J}.

The sum R=ψ−∑_{i in I} f_i of the 10−m remaining rows satisfies

    D := 8[PR,Π_B R] − (9−m)|R|² ≤ 0.

Indeed the 10−m vectors 2(P+Π_B)f_i−f_i on those rows have
squared norms t_i by triangle freedom. The squared norm of their
sum is |R|²+8[PR,Π_B R], at most (10−m)|R|² by Cauchy. Expanding D,

    D = (m−1)|ψ|² − (7+m)∑_{i in I} t_i + 8∑_{i≠j in I} [P_i,T_j].

For each pattern below the [integer data](../search/degree30/forest.json)
give a positive scale L, weights b and the lower triangle of a
positive definite matrix M satisfying

    tr(MG) + ∑_{i in I} b_i(t_i − ∑_{j adjacent to i}[f_i,f_j])
           + b_* (|ψ|² − ∑_{j in J} t_j) = L D.

Here b_* is zero except in the five-disjoint-edges case, where J
is the entire column context. Every weighted term vanishes by the
state sums. But G is positive semidefinite and nonzero, giving
0 < tr(MG) = L D ≤ 0.

The following rules suffice to check the identity.

* All three vectors of i pair to t_i with ψ. The f_i on the same
  side are orthogonal. Across sides a missing edge gives [f_i,f_j]=0
  and an allowed edge gives [P_i,P_j]=0.
* [f_i,P_j]=[P_i,P_j] and [P_i,T_i]=0. Across sides
  [f_i,T_j]=[f_i,f_j]. On the same side [f_i,T_j]=[T_i,T_j].
* **Disjoint rows** give [T_i,T_j]=0 because the two projections
  onto B are supported on disjoint subsets of its orthogonal basis.
  All projections use the original field before taking real parts.

## 2. Patterns and consequences

A digit k denotes a path with k edges. S and T denote the stars
with three and four edges, Y the three-edge star with one edge
subdivided, and L a singleton row. Concatenation means disjoint
union. The patterns need only appear on the **selected** rows.
Other rows may use the same columns.

| Forbidden patterns | Matrix orders | Scales |
|---|---|---|
| 4, T, Y | 28, 28, 28 | 256, 32, 64 |
| L2, L1111 | 22, 43 | 256, 64 |
| 11111 | 46 | 256 |
| 32, S2, S11 | 37, 37, 40 | 4096, 128, 4096 |
| 3111, 222, 2211 | 49, 46, 49 | 128, 2048, 256 |

By [two-row expansion](33-two-hall.md), pairs are distinct and
avoid a singleton if present. By [three-row expansion](35-three-hall.md)
there is no triangle. A four-cycle contradicts [four-row
expansion](32-middle-hall.md), and a longer cycle contains the
forbidden path 4. A tree with at least four edges contains a subtree
with four edges. Its maximum degree is two, three or four, giving
4, Y or T. This proves the component bound.

If a singleton occurs, L2 forbids any two incident edges, and
L1111 rules out four disjoint edges. Otherwise select any five
edges. If a component has three edges, 32 and S2 exclude a
second component of size two, and S11 excludes a star with two
isolated edges. Without a three-edge component, 11111 leaves
only 221 and 2111. Thus the five-edge list is as claimed.

Finally select any six edges. A three-edge component would have to
be a path with three isolated edges alongside it, by 32, S2 and S11.
This is 3111. With smaller components, six edges on at most ten
vertices require at least two two-edge paths, giving 222 or 2211.
Every case is impossible. ∎

Run `python -S search/degree30/verify_forest.py` from the repository
root. It checks every coefficient identity and all leading minors
with integers. No search over ten-by-ten supports is involved.

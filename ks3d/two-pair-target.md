# A sufficient two-pair conjecture for the order with five short bases

**Update.** [Theorem 101.1](short-minimum.md) settles the conjecture
for a putative record using the additional tests at $x=0$.

In the setting of §§90–94, call an endpoint **available** if
it extends through the pole pairs of $J$ alone. Write $A_i,A_j$
for the available endpoints of the two survivor pairs in $J$.

**Proposition 95.1.** Both sets are nonempty, and every pair
in $A_i\times A_j$ must have a contact chain using only pole
pairs of $J$ internally. For each unavailable endpoint the
returning chain needs at least three distinct pole lines,
and at least four if there are just two splits.
With at least one unavailable endpoint, every available set
of size one forces the inequalities below, where $i$ denotes
that survivor, $c_k=\cos d_k$ and $\xi=49/100$.

$$
 c_i^2 c_j\le \xi,\qquad
 c_i c_j\le \xi \quad\text{if both sets have size one}.
$$

If either set were empty, its survivor pair and the pole
pairs alone would be inconsistent. Their implication graph
would give a contradictory component of the original graph
or a subgraph of one. More precisely, apply the proof of
§91 to this smaller list. It only uses the end conflicts
through pole pairs and bounds on the **full** list, including
the pinning of that survivor. If there is no chain between
two available selections they extend simultaneously by §12,
contradicting the inconsistency of $J$.

For an unavailable endpoint Lemma 12.3 bounds its squared
height by $\xi$. The other endpoint therefore has height
at least $c_i/\sqrt\xi$. If both $j$ endpoints are available
take the larger, of height at least $\sqrt{c_j}$. If only
one is available it has height at least $c_j/\sqrt\xi$.
Multiplying and using the chain bound gives the inequalities,
provided $c_j\ge\xi$ in the singleton case for the first
inequality. When $c_j<\xi$ that inequality holds directly.

Finally every split factor is strictly below two by §94.
Thus §77 gives squared height above $1/8$ for three splits
and above $1/4$ for two. Lemma 12.3 gives the line counts
since $\cos^3(\pi/3)=1/8$ and $\cos^4(\pi/4)=1/4$.

**Conjecture 95.2.** In a putative record of this order the
pole pairs cannot simultaneously realize the returning chains
for unavailable endpoints and the full rectangle of cross
chains between available endpoints, for any two survivors
on different direct paths satisfying §§90–94.

This would exclude the order. The case of four available
endpoints is reduced in §94 to three splits at a single
interval. Otherwise a useful target is to couple a returning
chain to a cross chain from the other endpoint of the same
survivor. Their admissible internal heights and projected
directions use the same small list of pole pairs. The
conjecture alone would leave other nonrepeated orders,
large projection classes and the possibility of more than
five survivors at every centre.

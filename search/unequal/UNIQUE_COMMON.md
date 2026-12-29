# Uniqueness at the two-row common-neighbor bound

**Result.** Let $A$ be a positive ten in a three-context GHZ realization. Fix either other context $B$. At most one unordered pair in $A$ has exactly five events in $B$ outside its common list. Its probability sum is strictly below $4/25$. This holds over both fields and in every dimension, for arbitrary opposite context sizes and every triangle-free extension.

In particular, between two tens there can be **at most one $K_{2,5}$ in each orientation**. Existence of even one such subgraph remains open.

## A disjoint second pair is impossible

By [the common-list theorem](COMMON.md), five is the fewest exceptions for any pair. Use the same two matrices $G,J$ as in its two-row argument. With five exceptions, the two complementary inequalities become
$$
9p-1-8(b,c)\ge0,\qquad12q-4-8(V,Z)\ge0.
$$
The first certificate gives a contradiction on adding $25p\ge4$. Hence two disjoint pairs would have combined mass less than $8/25$, whereas the cap on the other six events requires mass at least $1/3$. Equivalently, the pair costs more than $14/25$ of the unit deficit in $A$.

## A second pair sharing one row is impossible

Suppose $x,y$ and $x,z$ are such pairs. Partition $B$ into four groups.

* The first group consists of events outside both common lists. Its size is $h$.
* The next two groups meet exactly $x,y$ or exactly $x,z$ among the three rows. Each has size $5-h$.
* The last group meets all three. Its complement has size $10-h$.

We have $h\ge1$ because $x$ cannot see all of $B$. Indeed any neighbor in the third context would then miss all of $B$, contrary to the state sum. We have $h\le4$ by the three-row bound of at least six exceptions. No conditions on contacts with the first group are needed.

Use the real Gram matrix of $\psi$ and triples $f_i,P_i,T_i$ at the three rows and four groups, as in [the forest test](FIVEANY.md). Here $f_i$ is the sum of the weighted vectors in that group, $P_i$ its projection onto the third context, and $T_i$ its projection onto the opposite context among $A,B$. All projections use the original field. Every triple has state products $p_i=\|f_i\|^2$. The four group columns for each of $f,P,T$ sum to the state column.

* Within one context the $f_i$ are orthogonal. Across contexts a noncontact forces $(f_i,f_j)=0$ and a full contact forces $(P_i,P_j)=0$ by triangle freedom. Both are free across the first group.
* Always $(f_i,P_j)=(P_i,P_j)$. Within one context $(f_i,T_j)=(T_i,T_j)$. Across contexts $(f_i,T_j)=(f_i,f_j)$. For a singleton $(P_i,T_i)=0$.
* For any union of $n$ events write $p$ for its mass and $u$ for the inner product of its two projected sums. Use $8u\le(n-1)p$ by Cauchy applied to the individual images under twice the sum of the opposite projections minus the identity. Each image has the original norm. If $s$ events remain, applying this to the complement gives $8u\le(s-9)+(17-s)p$.

Apply the cap $9p_i\le n_i$ to each of the first six triples. Use both group inequalities on each pair of rows and on all three. Use the direct inequality on each of the first three groups of $B$ and the complementary one on its last group and on the common list of $x,y$. The last group's own size is unused. Each $h$ gives one contradiction of matrix order 22.

[unique_common.py](unique_common.py) checks [five integer certificates](unique_common.json.gz) by the residual method of [MODEL.md](MODEL.md). All coordinates are unscaled real Gram entries of modulus at most one. Run `python3 -B -S unique_common.py`.

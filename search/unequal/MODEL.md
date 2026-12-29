# Using two marked events with three named context sizes

This is a subset of the [audited model](../audit30/README.md). Nothing here imposes a dimension constraint. The arguments work over the real or complex numbers. Use unit events $g_i$ in three orthonormal families, a common unit state $\psi$, and phases such that $f_i=\sqrt{p_i}g_i$ sum to $\psi$ in each family. Use only positive events. The graph of nonzero overlaps has no triangle. All arguments work in any triangle-free extension unless they explicitly require maximality. Real parts of inner products are taken after projection.

## Coverage

In [profiles.py](profiles.py), order the contexts as $A,B,C$ of sizes $a,b,c$. For the first marked event in $A$, record the numbers of neighbors in $B,C$. The second is either another event in $A$ or an event in $B$. For each context, *excluding the marked events*, store the three counts of neighbors private to the first, private to the second, and common to both. The unrecorded set contains the remaining events. The adjacency bit records the edge between the marked events. Given two list lengths, varying the intersection from the pigeonhole minimum to the smaller length covers every possibility.

Here are the tests in the code. See the [local derivations](../audit30/input/inputs.md) for the size-independent probability estimates.

* Each degree is positive by the state sum and smaller than the target size by triangle freedom and positivity of the other degrees. The two neighbor lists of a root form a zero rectangle. So do the common neighbors on one side and the union of the two lists on the other side for roots in $A$. For a nonedge across contexts, common neighbors avoid every neighbor of each root in the other root's context. Apply [strict expansion](SHIFTED_HALL.md) to all these rectangles and to each same-context two-root union. For a nonempty proper rectangle with $s$ rows in size $n$ confined to $k$ columns, the test is $k\ge\max(1,t+1_{2\le t\le8})$, $t=s+10-n$, in each orientation. If two rows see an entire opposite context there are already at least nine columns.
* With degree $k$ towards size $n$, neighbor probability lies between $\max(0,(k+9-n)/9)$ and $\min(1,k/9)$. Given masses $x,y$ of the two lists, the third sector has mass $z=1-x-y$. Bessel gives $p_i(1/x+1/y+1/z)\le1$ with all three masses positive. At the minimum of the reciprocal sum, all free masses are equal to one another by differentiation. Testing each of $x,y$ as free or at either endpoint gives an exact upper bound. The code stores it on the scale $10p_i$.
* A leaf (one neighbor in at least one direction) has $p_i\le1/25$, so it costs at least $16/25$ in deficit $1-9p_i$. A size $a$ context has total deficit $a-9$. In particular two distinct leaves in the same ten-event context are impossible. Leaves cannot be reciprocal since the unique edge would force equal probabilities, contradicting $p_i\le p_j(1-9p_j)/(1-5p_j)<p_j$.
* Cross-context edges have no common neighbor. In a maximal triangle-free extension every cross-context nonedge has a common neighbor. On an edge out of a leaf the two third-context lists therefore partition the third context. For same-context roots, a private neighbor of the first on one side forces a private neighbor of the second on the opposite side by the same witness argument.

The **raw** mode stops short of assuming maximality or minimality. It allows nonedges without witnesses, repeated lists and even two roots with neither path order available.

The **maximal** catalogue additionally assumes that merging two events is impossible. This is valid for a globally smallest example. It is also valid under uniform probabilities within each context of the three target triples, since the merged probability would exceed $1/9$. If neither three-step path order between two events of one context exists, replace the two weighted vectors by their sum. The two lists of the new event are contained in the old unions, which have no edges between them. Thus at least one path order must exist. In particular every list to a fixed target is distinct, so $s$ members confined to $k$ columns require at least $s$ distinct nonempty subsets of these columns of the permitted degrees. Count singleton subsets only up to the leaf budget. This is the function `supply`. An event with degrees $(1,1)$ would have neighbors $y,z$ in $B,C$. Maximality makes $y$ adjacent to all of $C$ except $z$. Every $A$-neighbor of $y$ can then see only $z$ in $C$. Distinctness leaves just one, giving forbidden reciprocal leaves.

## A uniform specialization

For $p_i=1/a$ in every size $a$ context use the reciprocal test with exact masses $d/b,e/c$. Also $2/a>8/45$ for $a\le11$, so the [chain inequality](CHAIN.md) forces both private cells nonempty on each side.

In a uniform ten-event context, suppose $i,j$ have no common neighbor on either side. Put $D=2F-3I-3\psi\psi^*$ for the sum $F$ of the three context projections. Then $D\psi=0$, $\|Dg_i\|^2=1-9p_i=1/10$ and $g_j^*Dg_i=-3/10$. Equality in Cauchy forces $Dg_i=-(g_j-\sqrt{p_j}\psi)/3$. For a neighbor $w$ of $i$, triangle freedom gives $g_w^*Dg_i=g_w^*g_i-3\sqrt{p_i p_w}$. Since $w$ misses $j$, the overlap must equal $10\sqrt{p_i p_w}/3$. Summing against the state gives mass $3/10$ in each list. This is impossible in a uniform target of size eleven or twelve. This adapts the matching argument of [Theorem 3.28a](../../exclusions/15-uniform-exclusion.md).

[local.py](local.py) uses the single-profile Gram described below, sets its frequency to one and fixes every root and cell mass to its uniform value. It checks [230 local integer certificates](uniform31.json.gz) for $(10,10,11)$, counting each orbit just once. The certificates only involve one profile at a time. In the following table the order of the first root is canonical under the exchanges described below.

| Pair | Initial orbits | Excluded |
|---|---:|---:|
| Same ten | 145 | 88 |
| Same eleven | 290 | 94 |
| Cross nonedge | 227 | 48 |
| Cross edge | 75 | 0 |

In particular write degrees towards the other ten first and the eleven second. The five possible types in a ten-event context are $(3,3),(3,4),(3,5),(4,3),(4,4)$. If **both common counts are at least two**, both equal two, and the unordered pair of types belongs to
$$
\{\{(3,4),(4,3)\},\ \{(3,4),(4,4)\},\ \{(4,4),(4,4)\}\}.
$$
Two events of type $(3,3)$ share at most one neighbor per side and at least one in total. The checker prints these lists directly from the remaining orbits. This is relevant to the statistic $\sum_{i<j}(m_{ij}-1)(n_{ij}-1)$ of Theorem 3.28a. Only the displayed three type pairs can contribute positively in either ten, and each such contribution equals one. None of the survivors is asserted realizable.

## The linear and Gram constraints

[unequal.py](unequal.py) uses the [base identities](../audit30/base/README.md) with the following sampling and coefficient choices. Sample a physical order of contexts uniformly among those giving the requested size tuple. Then sample the first root uniformly in $A$, and its partner uniformly from $A$ minus that root or from $B$. Every average includes the indicator of the prescribed type. Only permutations preserving the sizes are used for global moments. Swapping the roots preserves the probability of the ordered sample if one also swaps the context order for cross pairs. For pairs in $A$, exchanging the unused context names changes the order to $(a,c,b)$. This proves all identifications in `sym`, including those fixing an orbit representative. No averaging exchanges a size ten with a size eleven while leaving their roles fixed.

* **One profile.** Use ten times the real Gram matrix of $\psi$, both $f$ roots, sums of $f$ over nonempty recorded cells, and the projections of a root onto every incident cell in a context containing neither root. Entries among disjoint cells in one context vanish. So do entries between cells in different contexts with a shared adjacency bit, by triangle freedom. Each projection paired with its root gives its own squared norm. Pairing with the other root gives the product of the two projections for a shared cell, and zero otherwise. State products and the sum over all incident cells are fixed by the state equation. A cell of size $k$ has mass between zero and $k/9$, also for the omitted cell. The two root diagonals satisfy the sector and leaf bounds. On a directed leaf edge use the two [tangents](../audit30/input/inputs.md) $4p_i+9p_j\le1$ and $625p_i+495p_j\le64$. With one missing path order, use $p_i+p_j\le8/45$, and with both absent use $p_i+p_j\le1/9$ by merger. With no common neighbors use $9p_i+p_j\le1$ and its reverse.
* **Labelled moments through four vertices.** Average an induced triangle-free pattern, optionally marked with $10p_i$ or $10\operatorname{Re}(f_i^* f_j)$. Use positivity of frequencies and the mass bounds, and the nonnegative squared norms of $f_i\pm f_j$. Each new vertex ranges over the unused members of its own context. Splitting over incident patterns preserves the old average. To obtain the state equations sum over that vertex, multiplying the average by its context size minus the number already drawn. Profile entries involving cells expand into the same marked moments by choosing members. Multiplying by cell counts adds draws, allowing repeated choices, through order four. The implementation uses `System.exchange` and `System.match`.
* **Directed edges and sums over a middle vertex.** For $i\sim z$ put $R_z=g_zg_z^*$. Use the Gram of $f_z,R_z f_i$ with scale ten and the slack $10(\|f_i\|^2-\|R_z f_i\|^2)$. In a cell adjacent to $i$ sum the list
$$
1,\quad 10p_i,\quad 10p_z,\quad 10\operatorname{Re}(f_i^*f_z),\quad 10\|R_zf_i\|^2
$$
over its members $z$, adding $10\operatorname{Re}(f_j^*f_z)$ and $10\operatorname{Re}(f_i^*R_z f_j)$ if the partner $j$ is also adjacent. Compute it instead by choosing $z$ first. There are $d_J(z)-1_{J=A}$ choices of adjacent $j$ in partner context $J$ and $|J|-d_J(z)$ choices missing $z$. For the last two entries sum the adjacent $f_j$ against $z$, subtracting the first root when $J=A$. The two sides of the identity multiply their averages by $|J|-1_{J=A}$ and the size of the context of $z$ respectively. All middle degrees are combined in one class.
* **Grouped Gram matrices.** For fixed ordered root degrees use $\psi,f_i,S_B,S_C,P_B f_i,P_C f_i$, with $S_X$ the sum of neighboring $f$ in $X$. Append the sums of partners grouped by profile, in separate blocks for $A,B$. Partner columns are orthogonal. Their entries are partner averages multiplied by $a-1$ or $b$. The sums over all partners including the root in $A$ reproduce the state column. Entries of the leading block computable in both orders agree. Keep the five nonstate leading vectors and combine partner columns by adjacency and common counts, a congruence. In the same-context table use $\sum_{j\ne i}P_X f_j=\psi-P_X f_i$ against $S_Y,P_Y f_i$ for distinct $X,Y\in\{B,C\}$, whose products against $P_X f_i$ vanish.
* **Optional second projections.** [twice.py](../degree30/twice.py) appends $P_C S_B,P_B S_C,P_C P_B f_i,P_B P_C f_i$ to the five leading vectors. Use the actual exchanged view $(a,c,b)$ for the partner in $C$. The [vector list and entries](../audit30/base/README.md) are unchanged with the new partner counts. [control.py](control.py) checks every entry in these blocks against direct products.
* **Optional root counts.** The `star` rows fix the root degrees. Count $A$–$B$ and $B$–$C$ edges at each end, and bound the leaves in each context by the deficit budget, with weights one and $10p_i$. Include the full [distance inequality](../audit30/input/inputs.md) $9p_i+\sum_{j\text{ distant}}p_j\le1$, where distant partners have no common neighbor with $i$.

Every scalar coordinate is an average of an indicator, a marked product, or ten times a real inner product of vectors of norm at most one. This includes the projected sums, since an orthogonal sum of event vectors from one context has squared norm at most one. Thus $|x_i|\le10$ even for the auxiliary variables. For each integer certificate form a signed combination of equalities, a nonnegative combination of slacks, and the trace pairing of each PSD block with its supplied integer factor times its transpose. If the result is $c+\sum_{i>0}r_ix_i$, [verify.py](../degree30/verify.py) checks
$$
0\le c+\sum r_ix_i\le c+10\sum|r_i|<0.
$$
This integer check alone decides separation. In particular a small positive numerical objective cannot settle a case.

## Two 32-event uniform tests

With uniform weights in each context, the same single-profile test excludes 328 of 1,078 orbits in $(10,10,12)$ and 418 of 1,435 in $(10,11,11)$, using maximal extensions. [local.py](local.py) checks [the first](uniform32a.json.gz) and [the second](uniform32b.json.gz) with the same integer procedure. In either case two events in a ten sharing at least two neighbors on each side share exactly two on each. In the first case order the targets by increasing size. In the second the degrees can also be exchanged simultaneously. Writing $ij$ for $(i,j)$, the remaining unordered type pairs for those intersections are

| Sizes | Possible endpoint types after these tests |
|---|---|
| $(10,10,12)$ | 34 with 44, 35 with 43, 35 with 44, 44 with 44 |
| $(10,11,11)$ | 34 with 44, 35 with 53, 44 with 44, up to exchange |

The [three- and four-root argument](UNIFORM.md) is only claimed for the 31-event triple.

# Joint relaxation for unequal context sizes

This continues the [two-root model](MODEL.md). All statements below use positive events over either field in any dimension. The unit of probability is still $t_i=10p_i$, even for sizes other than ten. All formulas use the physical orders giving the specified size triple. Write $(a,b,c)$ for the sizes of $(A,B,C)$. When a sum runs over the actual three contexts, equal sizes contribute with their physical multiplicity.

## Frame moments

[joint_density.py](joint_density.py) adds the [edge and sector rows](../audit30/base/README.md#sector-rows). For each cross edge use the conditional integrands $|g_i^*g_j|^2,t_it_j/2$ with indicator of the profile, identifying the two orientations. For each root degree use $t_i^2/2$, identifying the exchanged view and reversed degree. These coordinates have modulus at most one. The cap $t_i\le m/n$ uses the sector and singleton caps in the basic model, plus the [degree-two](SIMPLEX.md) and [degree-three](ROWCAPS.md) bounds. The products of these slacks with the other endpoint's probability, overlap square or cap slack are nonnegative. The edge block uses the complex scalars $g_i^*g_j,\sqrt{t_it_j}$ with the real inner product.

For an event $i$ and sector $B$, use the sums over its neighbors in $B$ of overlap squares, $t_it_j$, $t_i$ times overlap squares and $t_j$. Thus the multiplier of the cross pair average is $b$. For $C$ use $(a,c,b)$ and the reversed root degree. The two sectors are orthogonal. Their complement has state mass at most
$$
\min(9,b+c-9-d_B-d_C)/9
$$
since the first two sectors carry at least $(d_B+9-b)/9,(d_C+9-c)/9$. This replaces the parameter $k/9$ in the [four-column factorizations](../audit30/base/README.md#sector-rows) for that sector. No fixed dimension or uniformity enters.

Write $\delta_i=1-9p_i$. For a fixed root $i$, the sum of $100\delta_i\delta_j$ over neighbors $j$ in $B$ is at most $100(b-9)\delta_i$. Multiply each of the three pair sums by the total deficit in the omitted context, and add. This counts $100\delta_i\delta_j\delta_k$ once per edge in the triple. Its sum is at most $200(a-9)(b-9)(c-9)$ by triangle freedom, also when a total deficit vanishes.

## Counts over an intermediate event

[joint_middle.py](joint_middle.py) uses the [capacity and fan identities](../audit30/base/README.md#marginals-and-fan) with no new variables. With $i\in A,z\in B$ adjacent, a partner $j$ sharing $z$ ranges over $A-\{i\}$ or $C$. In the first case $d_C(z)\le c-|N_C(i)\cup N_C(j)|$, in the second $d_A(z)\le a-d_A(j)$. At each threshold the difference of the partial sums selects the triples with the degree at most the threshold and its upper bound larger. Use the same five marks as in the equal case. When counting first over $z$ the number of partners is $d_A(z)-1$ or $d_C(z)$. When counting first over $j$, the partner multiplier is $a-1$ or $c$, respectively. For fan, every sum over a context has multiplier its size and every sum over other members of the root context has multiplier $a-1$. In particular the $B,C$ exchange uses two different multipliers in general.

## Controls

Run `python3 -B -S control_joint.py`. The control computes these additional coordinates directly from integer Gram data for H33 and the two split examples of [control.py](control.py). It checks all equations and signs and uses integer elimination on every block. The controls supply the observed profiles, bypassing any minimality or artificial degree restriction.

## Pair coverage and counts

Use [joint_catalog.py](joint_catalog.py) for a smallest counterexample in a **maximal triangle-free extension**, allowing zero amplitude on its edges. For 31 events the 30-event exclusion supplies minimality. At 32 events one must assume minimality or separately rule out mergers. The degree interval $[l,h]$ applies in all six directions in this extension. Both its endpoints matter in the distinct-list supply bound of [profiles.py](profiles.py).

* Enforce the [two misses](NO_CONSECUTIVE.md), [common list](COMMON.md), [far partner](FAR_GROUPS.md), [two sevens](TWO_SEVENS.md) and [eight-six](EIGHT_SIX.md) rules with their size hypotheses. Every possible root degree must have partners of each kind, namely same-context, opposite neighbor and opposite nonneighbor, for both orders of the other contexts. Thus iterative removal of a degree lacking any such potential partner preserves all actual profiles.
* If $i$ has a single neighbor $j$ in one direction, their lists in the remaining context partition it. Any missing member of the union would permit adding an edge at $i$. Consequently when that remaining size is $c$, the degree $y$ of $i$ into it must satisfy $l\le c-y\le h$ even on profiles in which $j$ is unmarked. With $h=5$ at 31 events this prohibits singleton lists between tens and forces both endpoints of any singleton edge to see exactly five members of the remaining ten.
* At $(10,10,11)$, bounds $1$ to $5$ leave **3,284** pair orbits, comprising 1,646 same-side, 1,222 cross nonedge and 416 edge orbits. Bounds $2$ to $5$ leave **2,879** orbits, respectively 1,427, 1,076 and 376. Without a degree cap, the corresponding totals are 12,589 and 6,655. None of these counts asserts that a profile extends to a graph.

[joint_counts.py](joint_counts.py) adds the following slacks.

* For a nonempty cell, the adjacency bits prescribe the list among any marked targets. Unmarked targets seeing a common mark with that cell are forbidden. With $u$ prescribed neighbors and $v$ free positions, at most $\binom{v}{k-u}$ members of that cell have degree $k$ towards that context, by list distinctness. For $k=1$ also apply the leaf budget. Fill from the largest $k$ down with the nondecreasing probability caps $1/25,2209/23425,71/640,1/9,\ldots$. This maximizes the upper bound on the cell mass. If there are insufficient lists the frequency vanishes.
* In a ten use the mass and uniqueness estimates for [one-step inclusions](ONE_STEP.md) across the two targets combined and for [five exceptions](UNIQUE_COMMON.md) towards one fixed target, with the [stronger mass bound](PAIR_FIVE.md) when that target has ten. Count at most [five far pairs](../../exclusions/21-far-pairs.md) and at most $b-2-d_B$ at any root by [the far group bound](FAR_GROUPS.md).
* Fixing the root degree, count with weight one or $10p_i$. Count the $A,B$ edges by summing degrees towards $A$ over $B$, and the $B,C$ edges by summing towards $C$. Use [30](TT_30.md) to [47](UPPER_47.md) between tens, [28 or more](EDGE_28.md) between ten and eleven and [26 or more](FIVEANY.md) involving any ten. For two tens, [at least one degree is at least four, each side has a degree at most four and four-regularity fails](FINAL_DEFECTS.md). A single departure from four is impossible by equality of the two degree sums. There are at most [four low events](FIVEANY.md) in a ten towards any fixed target and [six](SIX_LOW.md) in an eleven towards a ten. Use the [simplex bounds](SIMPLEX.md) for degree two and three and their six-low consequence across both targets of a ten.
* Each event of a ten has at least one [neighbor with two onward contacts](NO_SINGLETON_COVER.md) in each order. The sum of its signed products against such neighbors is [positive](SINGLETON_MASS.md). We use the weak inequality.
* To require a singleton anywhere, sum the expected counts over all six physical orders and require at least two, since each root context comes first twice. For an ordered pair of sizes and a degree threshold count across all physical orders matching the direction and require at least one. Thus one may test high degrees without capping any other direction.

The positive controls bypass distinct-list and maximality conditions but exercise the size-dependent inequalities that apply on the observed supports.

## Full model

Build with `joint.problem(shape,lo,hi)`, using a sorted tuple from [profiles.py](profiles.py). For a split at degree five the branches are `lo=2,hi=5` and `lo=1,hi=5,require_leaf=True`. The higher-degree complement at 31 events is covered by three tests with `lo=1,hi=11` and `high=(a,b,6)` for $(a,b)=(10,10),(10,11),(11,10)$. These overlap. A test requires a checked contradiction before it can exclude its branch.

The following notes give the remaining families and their independent controls.

* [Projection products, square defects, trace and word inequalities](JOINT_SPECTRAL.md)
* [Exchanging marks, path moments and four-cycles](JOINT_SWAPPED.md)
* [Incident edge and projected neighborhood sums](JOINT_INCIDENCE.md)

Run `python3 -B -S control_full.py` for the integrated check. With the observed profiles of the three witnesses, the same labelled vector data must assign all shared coordinates consistently. After clearing denominators the checker tests the coordinate bound, all equations, signs and PSD blocks by integer arithmetic. The tests on larger witnesses use generic bounds on the frame. The sharper [target-specific spectral inequalities](SPECTRUM.md) require their own proofs. Passing these tests cannot establish necessity on its own.

### Refinement

Use `refine="full"` to include the partner's two ordered degrees in each second-projection block of [joint_refine.py](joint_refine.py). In modes `side` and `flags` clip each degree to the interval $[2,4]$ or keep only whether it is at most two. The common counts and adjacency are retained throughout. The groups partition partners within one context, so their sums are orthogonal. Their entries against the leading vectors are the same [marked products](../audit30/base/README.md#twice) summed only over the indicated partners, with factors $a-1,b,c$ respectively. The redundant copy of the root vector is omitted. Exchanging $B,C$ swaps indices $(1,2),(3,4),(5,6),(7,8)$ of the leading vectors, so the two views' second-projection variables agree after that permutation. This also applies when the sizes agree and the root degrees differ. The full integer control includes this refinement.

### Counts and conditional second moments

The option `covariance="full"` adds two further families. Use `"side"` to clip the degrees used to group partners and populations to $[2,4]$. The input profiles still use the full degrees.

* [Population moments](joint_population.py). Index each event by its physical context and its two degrees towards the other physical contexts, ordered by context index. For a class $H$ put $n_H=|H|$, $T_H=\sum_{i\in H}t_i$, $V_H=10\sum_{i\in H}(f_i-p_i\psi)$. Include the Gram matrices of the scalars $1,n_H,T_H$ and the vectors $V_H$, averaged over size-preserving permutations. The last class in each context can be omitted. Expand all products into ordered pair sums, with multipliers $a(a-1)$ or $ab$ and a separate diagonal contribution for same-context pairs. In the vector Gram each term is $100\operatorname{Re}(f_i^*f_j)-t_it_j$. All these coordinates already exist. For single classes, classes of a fixed side degree, and low events, use $(n_H-m)(n_H-m-1)\ge0$ at integer $m$.
* [Conditional moments](joint_covariance.py). Store the average of $t_i^2$ on each directed profile, identifying the two orientations of the unused contexts on a same-context pair and reusing wedge coordinates on edges. Each new coordinate is bounded by $100/81$. Sum back to the existing second moment of the root. On nonedges include the Gram of $1,t_i,t_j$. Multiply the root cap by $t_i$ and do the same with the far and comparable pair inequalities when applicable. For a side $X$ containing neither mark, $t_i^2\le M_X\cdot 10\|P_X f_i\|^2$ by Cauchy with $S_X(i)$, where $M_X=10\|S_X(i)\|^2\le 10d_X(i)/9$. This gives the projection slack.

Finally, fix the root degree. Sum the scalar Gram of
$$
t_i,\ M_B,\ M_C,\ t_j,\ (1_{j\text{ in partner class }K})_K
$$
over the $a-1$ or $b$ partners. The first three columns use the existing mass moments. The fourth against these three uses $\sum_j t_j=10-t_i$ or $10$, and against itself uses the new second moments in reverse. The class indicators are orthogonal. Their entries are partner sums of the profile marks, grouping by adjacency, partner degrees and common counts capped at two. This tests that variation in the conditional means fits the same root variance across both partner choices. The [full control](control_full.py) uses these rows and the [direct labelled calculation](control_swapped.py) of the extra second moments.

## The first integer separation at 31 events

**Proposition.** Suppose a positive $(10,10,11)$ realization in any real or complex dimension has a maximal triangle-free extension in which every directed degree is three or four. Then at most one event of the eleven has degree four towards both tens. There is no assumption on the probabilities. The extension hypothesis includes the lower bound of three.

Indeed, two identical lists in a maximal extension would allow merging a pair, giving a paradox on thirty events, ruled out by the [audit](../audit30/README.md). Thus the maximal catalogue applies. Use the full partner refinement, population and covariance constraints above with $l=3,h=4$. For order $(11,10,10)$ let $r_{44}$ be the frequency of roots of degree $(4,4)$. On both physical orders $11r_{44}$ counts the very same events after averaging over the root. To require two such events append $11r_{44}-2\ge0$.

Run `python3 -B -S joint_cert.py`. The [checker](joint_cert.py) rebuilds the model and checks [integer multipliers and factors](joint_c44.json.gz) against 10,404 variables and 1,775 positive semidefinite blocks. All scalar coordinates have modulus at most ten by the bounds in the linked derivations. The combination of equalities, nonnegative inequalities and PSD factors gives
$$
0\le -216110398376027374332572 + \sum_{i>0} c_i x_i
\le -216110398376027374332572 + 2106832674634533939610 < 0 .
$$
No solver tolerance enters. In particular any two events from the eleven sharing three neighbors in **each** ten must now have types $(3,4)$ and $(4,3)$, in some order. Indeed, equal lists are impossible, and a strict inclusion on one side reverses on the other by maximality. For two degree-four lists on both sides one would have had two $(4,4)$ events.

### At most 35 edges between the tens

Under the same degree hypotheses the number of edges between the tens lies between **31 and 35**. The lower bound follows from [Theorem 3.22e](../../exclusions/96-subcubic-independent.md) since every degree is at least three. In each ten exactly $u=|E(A,B)|-30$ events have degree four towards the other. Thus $u$ equals ten times the total frequency of types $(4,3),(4,4)$ in order $(10,10,11)$, even after averaging the two orders.

Append $u-6\ge0$ to the same system as above, independently of the first certificate. The [second certificate](joint_tt36.json.gz) checked by the same command gives
$$
0\le -687950352514363078263815 + \sum_{i>0} c_i x_i
\le -687950352514363078263815 + 4828110427357404467770 < 0.
$$
This bounds the size of the **extension**. In particular it leaves at least five degree-three events toward the opposite ten on each side.

### At least 32 between the tens and at most 71 incident with the eleven

Two more integer tests under the **same degree-three-or-four hypothesis** improve the lower endpoint and restrict the eleven simultaneously. They use the same base rows without the previously added tests. For the [lower endpoint](joint_tt31.json.gz), append $1-u\ge0$. This gives
$$
0\le -174909789274947915668752+1069296676212390036710<0.
$$
For the [other two pairs](joint_mixed72.json.gz) take $v$ to be ten times the total frequency of $(3,4),(4,4)$ in order $(10,10,11)$. This averages the two counts of degree four towards the eleven. Thus the number of edges incident with the eleven is $60+2v$. Append $v-6\ge0$, obtaining
$$
0\le -176723899666078263812164+1895290244897531140130<0.
$$

Consequently the pair of tens has **32 to 35 edges**, and the eleven has **66 to 71** incident edges. Each event in the eleven sends at least three edges to each ten. The number of degree-four directions out of the eleven is at most five, so at least six events there have both degrees three. If one event has both degrees four, at least seven have both degrees three. Each ten has at least three degree-four events towards the eleven since that pair has at least 33 edges. These are constraints on a maximal extension, with no numerical closeness to uniformity required.

## Completing degree-class projections

The optional [quotient extension](JOINT_QUOTIENT.md) retains the full Gram of all projections of centered degree classes. It resolves the state column on nonedges by partner class, so that the three missing cross products enter both the local and the global tests. Call `joint_quotient.apply(s)` after building the full model. In the degrees-three-and-four case this costs 42 more scalar coordinates. Run `python3 -B -S control_quotient.py` for direct entry checks on the witnesses.

## Strengthening without new coordinates

Call [joint_strength.apply(s)](joint_strength.py) after building the full model. The two-tens conditions are activated only with two contexts of size ten.

1. For a root in either ten, $12000t_i-2413>0$ by the [sign argument](TT_HIGH_FLOOR.md). Multiply by one, the partner mark $t_j$, the partner cap slack and the root cap slack. For every cell inside a ten sum the same floor over its members. Use $36Q\ge649$ by the [overlap bound](Q.md) and $20(t_i+t_j)\le37$ on double exchanges by the [one-step bound](ONE_STEP.md).
2. Keep the nine leading columns in the [incidence](JOINT_INCIDENCE.md) table after projecting them onto the root context $A$. Append the same-side refined partner columns. Their entries against the leading vectors are unchanged by this projection and the whole Gram uses scale 100.
3. For each root $i$, expand $P_A S_B(i)$ and $P_A S_C(i)$ along the events $j\in A$. The $j=i$ contribution to each of their inner products is $p_i$. Consequently for $k=1,2$ the difference $\mathcal A_{1k}-\mathcal A_{00}$ in the rooted projected Gram, summed over degrees in a fixed clipped class, equals $10(a-1)$ times the sum over corresponding [swap profiles](JOINT_SWAPPED.md) of the norm ($k=1$) or mixed moment ($k=2$). The latter moments use scale ten. These equalities hold before summing over the clipped classes.
4. Include the [degree-class projection tests](JOINT_SPECTRAL.md#projecting-entire-degree-classes). The integrated control exercises the projection steps on the observed witnesses.

### Reusing the four integer results

Only for the degrees-three-and-four problem at 31 events, [joint_range.apply(s)](joint_range.py) can use all four certificates above as prerequisites. In the population scalar Gram use the counts $u$ above, $h$ of double fours in the eleven, and $t$ of all degree-four directions out of the eleven. These counts lie in $[2,5],[0,1],[0,5]$, respectively. Multiply their endpoint slacks together and by $1,n_H,T_H,10n_H-9T_H$ for each physical class. Use consecutive-integer inequalities for each count, $h^2=h$, and zero frequency for every pair of distinct double fours in the eleven. The [compulsory four-cycle](FOUR_CYCLE.md) gives at least two ordered pairs sharing at least two neighbors on each side between the tens. These rows play no role in the four certificates from which their hypotheses follow.

## Joint checks on neighborhoods of degree classes

The [neighborhood tests](joint_neighbors.py) add no variables. For each physical class $H$ and context $X$ put $D_H(i)=|N(i)\cap H|$ for $i\in X$. If $H$ belongs to $X$ instead, put $D_H(i)=1_{i\in H}$. Use $L_H(i)$ for the corresponding sum of $t_j$ over these neighbors or the marked member. Let
$$
V_{H,X}=\sqrt{10}\sum_{i\in X} D_H(i) f_i.
$$

* Use the Gram of $\sqrt{10}\psi$ and all $V_{H,X}$ together. To evaluate the entries, write each class vector as the sum over $j\in H$ of its neighborhood vector $\sqrt{10}S_X(j)$, using $\sqrt{10}f_j$ for its own context. Products for distinct $j,k$ are present in the two-mark Gram, including the opposite mark itself on edges. Multiply by $a(a-1)$ or $ab$ before summing profiles. On the diagonal, the two neighborhoods are orthogonal, each pairs with its root to give $t_j$ at this scale, and its own diagonal is its scaled mass.
* For each fixed $X$ use the sum over its members $i$ of the scalar Gram of all $D_H(i),L_H(i)$. An ordered pair $j,k$ contributes $1,t_j,t_k,t_jt_k$ multiplied by its common count into $X$. If one endpoint is in $X$, the multiplier is the adjacency bit. For two distinct endpoints in $X$ the multiplier is zero. On the diagonal use the degree into $X$ or one for a member of $X$ itself.
* The same-target vector products are exactly $\sum_{i\in X}t_i D_H(i)D_K(i)$. Thus both Grams together give the scalar count Gram with each summand weighted by $10-9t_i$. For either ten in a two-tens problem also use $12000t_i-2413$. These matrices are PSD and have nonnegative entries. Also $D_H(i)(D_H(i)-1)\ge0$, with the linear term obtained by summing against the indicators of all root classes.

Use `joint_neighbors.apply(s)` for the first two steps and `joint_neighbors.weighted(s)` for the last. Each may take `"side"` as a second argument to group by clipped degree. The code takes principal submatrices to limit cost and uses one representative target per size for scalar blocks. Run `python3 -B -S control_neighbors.py` to check the entries against explicit vectors and counts on the three witnesses. The direct comparisons include omitted columns, with **9,801** ordered entries across the two groupings. The two-tens floor has its own proof and does not apply to these controls.

## Regenerating the integer certificates

[The optional proposal script](joint_solve.py) needs NumPy, SciPy and Clarabel. From this directory use, for example,

```
OPENBLAS_NUM_THREADS=1 python3 joint_solve.py c44 --out /tmp/separator.json.gz
```

The other original case names are `tt31`, `tt36` and `mixed72`. The last inequality in each test is the proposed violation. The script maximizes its nonconstant part, using a subset of equations and relaxing scaled scalar inequalities and PSD diagonals by a small amount. It projects the numerical dual blocks onto the PSD cone and uses a linear program to improve the residual with the scalar constraints and PSD diagonals. It rounds scalar multipliers at scale $10^{24}$ and triangular factors at $10^{12}$. Use `--save` or `--load` for raw numerical iterates.

Solver convergence and the choice of a numerical basis do not enter verification. A reported numerical error can still leave usable multipliers. The program writes the proposed certificate only after passing the full integer test and refuses to overwrite an existing file. For the published results, run `python3 -B -S joint_cert.py` without any numerical packages.

Two further neighborhood conditions require no new coordinates.

* [Scalar centering](JOINT_NEIGHBOR_CENTER.md) uses exact degree-weighted sums of the population moments, including when grouping by clipped degrees. Run `python3 -B -S control_neighbor_center.py`.
* [Projection products](JOINT_NEIGHBOR_PROJECTION.md) put neighborhood sums together with projected degree classes. This uses all mixed products available from a marked pair for selected target contexts, with more columns if the quotient variables are present. Run `python3 -B -S control_neighbor_projection.py`.

## At most three double fours in the two tens combined

Under the same maximal-extension and degree-three-or-four hypotheses as in the four original integer tests, write $a$ for the **total** number of events in the two tens with degrees $(4,4)$. Then $a\le3$. The [fifth certificate](joint_a44.json.gz) applies all four previous results through `joint_range`, along with `joint_strength`, `joint_quotient` and the unweighted `joint_neighbors.apply` blocks. In the order $(10,10,11)$ twice the mean count gives $a$, so append $20r_{44}-4\ge0$ in this order.

The command `python3 -B -S joint_cert.py` checks the four prerequisites before this test. On 10,446 variables and 1,807 PSD blocks the final contradiction is
$$
0\le -614306135485947341876519+5054815339007704455040<0.
$$
Use case name `a44` for the optional numerical generator. In particular at least one ten contains at most one double four. Together with the original certificate for the eleven, there are at most four double fours across all 31 events.

The [four-cycle inequalities](JOINT_CYCLES.md) use the five integer bounds to count pairs with three shared neighbors on each side.

[The neighborhood frame test](JOINT_NEIGHBOR_FRAME.md) retains the incidence identities after multiplication by each population count and applies the spectral upper bound to all class neighborhoods together. The state correction uses the deficit-weighted count Gram.

[Rooted moments and class counts](JOINT_NEIGHBOR_ROOT.md) couple both neighbor masses with the counts by degree class. They also retain the mass of one endpoint in the two ways of summing length-two paths. Run `python3 -B -S control_neighbor_root.py` for direct entry checks.

[Two versus three common neighbors](JOINT_SQUARES.md) gives incidence inequalities when just the two mutual directions between the tens have degree at most four.

## Split the covariance by adjacency

[The split test](joint_split.py) uses the same four scalar marks $t_i,M_B(i),M_C(i),t_j$ as in the conditional moment test. For a fixed degree of $i$ form two separate scalar Grams, over adjacent $j$ and over the other $j$ in $B$. Each has partner indicators by both degrees and by the exact common count in $C$. The first three marks are constant across the $d_B(i)$ or $b-d_B(i)$ partners. The sum of the fourth mark is $M_B(i)$ on edges and $10-M_B(i)$ on nonedges. Thus all three mixed moments with the fourth mark are known. Its square is the sum of reverse second moments, multiplying the pair averages by $b$ even on the edge subset. In each part, sum the available $t_i^2$ and $t_it_j$ pair marks back to their leading entries as well.

Use `joint_split.apply(s)` after joint covariance. There are no additional unknowns. Run `python3 -B -S control_split.py` for direct comparison of all 5,394 entries on the three controls.

[Orthogonal components of each deficit](TT_HIGH_RESIDUAL.md) yield pairwise Bessel tests on the products of deficits, in all dimensions and without fixed sizes. The rescaled Gram version simultaneously tests all cell signs. Run `python3 -B -S tt_high_control.py` for direct comparison on the three controls.

[Screening at 31 events](JOINT_SCREEN.md) uses the improved probability floors and ceilings, joint degree budgets and an inclusion-exclusion count of possible lists for each cell. It is optional and leaves the published certificate inputs unchanged.

[Reverse degrees in rectangles](JOINT_RECTANGLES.md) gives three ways to count the same triples and quadruples, weighting by the deficit at a chosen position. These give both new Grams without extra variables and a linear split by reverse degree.

[Two-step orthogonal remainders](JOINT_RESIDUAL.md) project off both neighbor lists of every intermediate event. They separate the energy bound according to whether the intermediate event meets the root.

[Correlated intersections](JOINT_CORRELATION.md) limits how often pairs share several neighbors in both other contexts when all degrees are at most four. The proof counts only contacts and allows degree two.

## The two tens together have more double threes than double fours

Assume a positive $(10,10,11)$ realization over either field in any dimension with a maximal extension having all six directed degrees in $\{3,4\}$. Write $D_{ij}$ for the number of events in the two tens combined with degree $i$ to the opposite ten and $j$ to the eleven. Then
$$
\boxed{D_{33}\ge D_{44}+1.}
$$
In particular at least one of the tens contains an event of degree three in both directions. Let $U$ count edges between the tens, and $V$ count all edges incident with the eleven. Equivalently **$2U+V\le139$**. With $V\le71$ the total number of edges is at most 105.

Indeed the number of degree-four directions out of the tens is $D_{34}+D_{43}+2D_{44}=20-D_{33}+D_{44}$. Counting by targets instead gives $2(U-30)+V-60$. In physical order $(10,10,11)$ with the ten first chosen uniformly, twice the sum of its degree-four counts towards the other ten and towards the eleven is the desired statistic after averaging.

Run `python3 -B -S joint_cert.py` to check the seven results in order. The new [integer certificate](joint_sum20.json.gz) excludes at least twenty such directions. Use full refinement and covariance as before, with [screening](JOINT_SCREEN.md) enabled. After the inequalities for [the sixth result](JOINT_CYCLES.md#at-most-two-selected-pairs-in-the-two-tens-combined) use the following.

* The [neighborhood frame](JOINT_NEIGHBOR_FRAME.md) with the count lift, both [square bounds](JOINT_SQUARES.md) including the [strengthening](JOINT_SQUARES_FULL.md), and the sixth result itself.
* The [rooted neighborhood moments](JOINT_NEIGHBOR_ROOT.md), [split covariance](#split-the-covariance-by-adjacency) and [rescaled deficit Grams](TT_HIGH_RESIDUAL.md), including the complementary source list.
* The [rectangle tests](JOINT_RECTANGLES.md) with all three deficit weights on distinct endpoint contexts. For endpoints in the same context only one endpoint weight is needed.

All new variables have absolute value at most ten, as required by the integer check. The last check has 12,890 variables and 2,692 PSD blocks. It gives
$$
0\le -421670823692265720708730+57105146183036627514110<0.
$$
The numerical polishing step reported an error. The displayed contradiction uses only the integer data.

[Rectangle covariance](JOINT_RECTANGLE_COV.md) retains the real overlaps and the two endpoint probabilities alongside the reverse degrees.

## The difference is at least five

Under precisely the same degree-three-or-four hypotheses as in the previous section,
$$
\boxed{D_{33}\ge D_{44}+5,\qquad 2U+V\le135.}
$$
This gives $32\le U\le34$, since each event of the eleven has two degrees of at least three. In increasing order of $U$, the limits on $V$ are $71,69,67$. There are at most 103 edges in total. At $U=34$ the eleven has at most one degree-four direction among all its events, so at least ten double threes.

The [eighth certificate](joint_sum16.json.gz) excludes at least sixteen degree-four directions out of the tens. It depends only on the first six results. In the seventh model, replace the extra rectangle panel for equal endpoint sizes by the [reverse-degree split](JOINT_RECTANGLES.md), [joint rectangle covariance](JOINT_RECTANGLE_COV.md), [intersection counts](JOINT_CORRELATION.md) and [two-step remainders](JOINT_RESIDUAL.md). The variables introduced by the split are averages over subclasses, with the same bound ten. Run `python3 -B -S joint_cert.py` to check all prerequisites and this contradiction on 13,376 variables and 2,723 PSD blocks,
$$
0\le -466971499815243673348598+69661961642575336795650<0.
$$

[Counting three or more common neighbors](JOINT_CORR_ANY.md) extends the correlation argument to the full degree range. The rows use how many events in the third context the common list must reach. Run `python3 -B -S control_corr_any.py` for scalar checks and controls with large common lists.

[Counting degrees at the two ends of a path](JOINT_TERMINAL.md) and [removing their common endpoint before centering](JOINT_TERMINAL_PROJECTION.md) give two families of Gram matrices. Neither family needs new variables or a degree restriction. Run `python3 -B -S control_terminal.py` and `python3 -B -S control_terminal_projection.py` to compare with direct sums.

[Counting ordered paths with a squared amplitude](JOINT_SCATTER.md) distinguishes singleton lists, where Cauchy is exact, from longer lists. It also recovers a mixed moment involving the shared neighbors in both contexts. Run `python3 -B -S control_scatter.py` for direct counts.

[Coupling all twelve class counts](JOINT_INVENTORY.md) leaves 213 possible populations after the first eight certificates, up to exchange of the tens. Match their full count Gram and optionally the products with class masses. Run `python3 -B -S control_inventory.py` for direct tests on all 213.

## The difference is at most eight

In the same maximal-extension case at degrees three and four,
$$
\boxed{5\le D_{33}-D_{44}\le8,\qquad132\le 2U+V\le135.}
$$
In particular there are 99 to 103 edges in total. At $U=32$ the range of $V$ is now $68$ to $71$. At $U=33$ it is $66$ to $69$ and at $U=34$ it is $66$ to $67$. For the [population test](JOINT_INVENTORY.md) use `qmin=12` to leave 200 possibilities.

The [ninth certificate](joint_min11.json.gz) excludes at most eleven degree-four directions out of the tens. Use the eighth model before imposing its last test, add the general common-list inequalities, terminal degree matrices and path inequalities above, and append $11-(20-D_{33}+D_{44})\ge0$. This proof does not yet use the population test. The command `python3 -B -S joint_cert.py` gives the following contradiction on 13,376 variables and 2,725 PSD blocks,
$$
0\le -722756197610445687886717+68301838026145379571360<0.
$$

[The principal cosines of the two tens](JOINT_ANGLES.md) obey a joint dispersion bound at degrees three and four. The tenth certificate implies that each **squared** cosine off the state is strictly below $79/100$.

## No double four in the eleven

**Proposition.** Suppose a positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension with all six directed degrees in $\{3,4\}$. Every event in the eleven has degree three towards at least one ten. There are exactly $V-66$ events of the eleven with a degree four, and the other $77-V\ge6$ events all have two threes. The two tens are still allowed up to three double fours between them.

To verify this, run `python3 -B -S joint_cert.py`. The [eleventh certificate](joint_no_c44.json.gz) uses the first six bounds and the eighth. It is independent of the ninth and tenth. Start from the eighth model before its last test. Use [the general intersection counts](JOINT_CORR_ANY.md), [both terminal degree panels](JOINT_TERMINAL.md), [the projection off the common endpoint](JOINT_TERMINAL_PROJECTION.md) in degree mode, [the full squared-amplitude equalities](JOINT_SCATTER.md) with both $E$ and $Z$, and the [213 count possibilities](JOINT_INVENTORY.md) without the optional mass lift.

For the last rounding step include $1-x,1+x\ge0$ for the following two kinds of unscaled coordinates. A [projection word](JOINT_SPECTRAL.md) is a real part of an inner product of a unit vector with its image under a product of contractions. An [incidence entry](JOINT_INCIDENCE.md) with key `inc_A` is a real Gram entry of vectors from $f_i$, either neighbor sum or their successive orthogonal projections, all projected onto the root context. Each has norm at most one. Taking averages with indicators preserves both bounds. This lets the generator cancel the remaining coefficients there using nonnegative integer weights.

Finally require the number of double fours in the eleven to be at least one. With 14,982 variables and 2,727 PSD blocks, the contradiction is
$$
0\le -269822034267878692518586 + 203061661027275235641260 <0 .
$$
Combining this with the ninth result leaves 142 possible populations up to interchange. Use $12\le q\le15$ and $h=0$ in the inventory notation.

[Third count moments with one marked event](JOINT_INVENTORY_COV.md) combine the probability of the event with all class sizes in the same Gram matrix. Use the existing inventory weights, with eight blocks before removing absent classes.

## Thirteen through fifteen degree-four directions

Under the same degree-three-or-four hypotheses, the number $q$ of degree-four directions out of the tens satisfies
$$
13\le q=2U+V-120=20-D_{33}+D_{44}\le15.
$$
This narrows the total edge count to 100 through 103. The [twelfth certificate](joint_min12.json.gz) uses the first six, eighth and ninth results. In the eleventh model use the compact signed [path bounds](JOINT_SCATTER.md) in place of exact energy matching, and use the 200 inventories with $q\ge12$. Keep the original variable for the double fours in the eleven. The twelfth result is independent of the eleventh.

In addition to the unscaled coordinates bounded in the preceding section, include $1\pm x\ge0$ for the [cross entries](../degree30/projections.py) of two projections onto a common cell. The two event vectors $g_i,g_j$ are orthogonal whenever the common cell is nonempty, by the context condition or triangle freedom. With $P$ its projection, $2P-I$ is an isometry, hence $|g_i^*P g_j|\le1/2$. Thus the scaled absolute value $10|f_i^*P f_j|$ is at most $5/9$ and averaging preserves the bound.

Append $12-q\ge0$. The exact check on 13,576 variables and 2,727 PSD blocks gives
$$
0\le -354873983179715884669018+307946512746133006969570<0.
$$
Together with the eleventh result this leaves 123 possible populations up to interchange, split as 26, 43 and 54 in increasing order of $q$.

[Counting edges from either end with a marked root](JOINT_EDGE_TOTALS.md) retains the root probability, its square, both neighbor masses and projected energies. The identities work for arbitrary sizes. The inventory gives extra weighted probability matrices in the three-or-four case.

[Both neighbor masses at the marked root](JOINT_MARKED_POPULATION.md) extend the preceding inventory covariance matrices from order eight to order ten. The new products use the counts with the root's two list masses.

## Five possible pairs of edge totals

For the positive maximal-extension case at degrees three and four, the two tens now have $q=13$ or $14$ degree-four directions. Equivalently
$$
\boxed{D_{33}-D_{44}\in\{6,7\},\qquad (U,V)\in\{(32,69),(32,70),(33,67),(33,68),(34,66)\}.}
$$
In particular there are at most 102 edges in total. The eleven contains at least seven double threes. If $U=34$, it consists entirely of double threes.

The [thirteenth certificate](joint_sum15.json.gz) excludes $q\ge15$. Take the eleventh model before its final test and use the 200 inventories with $q\ge12$. Include the [unrestricted angle bounds](Q_UPPER.md), the tenth result $80M\le23$, and its [individual squared-cosine bound](JOINT_ANGLES.md#using-an-individual-spectral-bound) with $r=79/100$. Include the cross-entry inequalities as in the twelfth test. This uses the first six results and the eighth through tenth. With 14,969 variables and 2,740 PSD blocks,
$$
0\le -963102435593752000976744 +15055333164674658454180 <0.
$$
Now combine with the eleventh and twelfth results. The 69 remaining class populations split into 26 at $q=13$ and 43 at $q=14$. This is a necessary list. It does not assert existence of any of the associated graphs.

[Integer counts of neighbors by class](JOINT_DEGREE_LISTS.md) require the neighborhood Grams to agree with whole lists of neighbors in the allowed populations. The two versions retain masses and probability deficits separately, or use unweighted counts alone.

## No double four anywhere

**Theorem.** Suppose a positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension with all six degrees in $\{3,4\}$. Then every event has at least one degree three. The two tens together have six or seven double threes.

The [fourteenth certificate](joint_no_a44.json.gz) excludes even one double four in the tens combined. Work from the screened profile catalogue. Delete profiles where **either** mark is in the eleven and has degrees $(4,4)$, by the eleventh result. Apply the same [partner-existence pruning](joint_catalog.py) as in the main catalogue. This is the option `omit44=(11,)` in [joint.problem](joint.py). Rebuild the eighth model before its final test on this reduced list. Then use the compact terminal and path tests and the 200 inventories as in the twelfth model, the [third count moments](JOINT_INVENTORY_COV.md), and the [principal-cosine tests](JOINT_ANGLES.md) as in the thirteenth. Use the same unit bounds as in the twelfth result. The inventory equations themselves assign weight zero to populations with a nonzero class missing in the catalogue. The proof uses the first six results and the eighth through eleventh, with no reliance on either subsequent bound on $q$.

Run `python3 -B -S joint_cert.py`. The last inequality for this test requires $D_{44}\ge1$. With 11,790 variables and 2,377 PSD blocks the contradiction is
$$
0\le -58235508445923098028316+8990436870970676062790 < 0.
$$

Now combine all the results. Only **nine populations** remain up to interchange. For each of the five edge totals in the preceding section, let $v,w$ count the degrees four sent by the eleven toward the respective tens, so $v+w=V-66$. Any unordered split determines all three populations by [the count formulas](JOINT_INVENTORY.md) with $g=j=h=0$. The numbers of splits are respectively $2,3,1,2,1$. None of these conditions excludes degrees below three or above four.

## The tens have 32 or 33 edges

At degrees three and four under the same assumptions, $U=34$ is impossible. The [fifteenth certificate](joint_tt34.json.gz) uses the eleventh result to delete double fours in the eleven as above. From the eighth model before its final test, use the common-list and terminal conditions and the full squared-amplitude equalities of the eleventh model. Use [the inventory with class masses](JOINT_INVENTORY.md) with $13\le q\le15$. Then add [all five edge-total bounds](JOINT_EDGE_TOTALS.md), [the conditional count matrices](JOINT_INVENTORY_COV.md), the same angle constraints as in the thirteenth model, and the same unit bounds as in the twelfth. This uses the first six and eighth through twelfth results.

Append $U-30\ge4$. For 14,130 variables and 2,657 PSD blocks, the integer check gives
$$
0\le -641320294112693508437780+173321625542754871490 <0 .
$$
Thus the possible pairs $(U,V)$ are $(32,69),(32,70),(33,67),(33,68)$. Combining with the fourteenth result eliminates the last of the nine populations above, leaving eight. Each mixed pair has at least 33 edges, so at least one of the mixed pairs has 34 or more.

## Exclusion of the entire three-or-four case

**Theorem.** For any positive $(10,10,11)$ realization over the reals or complexes, in every dimension, **every maximal triangle-free extension contains a directional degree at most two or at least five**. The qualification on maximality matters. Edges added to reach maximality may carry zero amplitude.

Suppose all six directions have degrees three or four. Rebuild the eighth model before its last test, this time deleting profiles with either mark a double four in **any** context by the eleventh and fourteenth results. Use the same terminal tests and full squared-amplitude identities as in the eleventh model. Use [the inventory with class masses](JOINT_INVENTORY.md) with $13\le q\le14$ by the twelfth and thirteenth results. Keep only the nine populations with $g=j=h=0$. Add [all five edge-total bounds](JOINT_EDGE_TOTALS.md), [both neighbor masses at a marked root](JOINT_MARKED_POPULATION.md), the angle constraints of the thirteenth test, [integer neighbor counts by degree class](JOINT_DEGREE_LISTS.md) and the unit bounds in the twelfth test.

* The [sixteenth certificate](joint_min13.json.gz) appends $13-q\ge0$. With 10,448 variables and 1,942 PSD blocks the exact check gives
  $$
  0\le -270986027069132185749660+79201825000361372110<0.
  $$
  Hence $q\ge14$ by integrality. This step does not use the fifteenth result.
* Independently of the sixteenth result, use $U\le33$ by the fifteenth, retaining eight populations in the same model. The number of $(4,3)$ events in the first ten equals $U-30$, since double fours are absent. The [seventeenth certificate](joint_sum14.json.gz) appends $q-14\ge0$. With 10,441 variables and 1,942 PSD blocks,
  $$
  0\le -341902265885945762226118+140475344257514826770<0.
  $$
  Hence $q\le13$.

This contradiction excludes the whole class without choosing any edges or probabilities. It leaves the degree-two and degree-five directions as immediate obstacles to extending the proof. A leaf also forces a degree of at least five by the partition identity above. The theorem alone gives no new lower bound on the number of events.

Run `python3 -B -S joint_cert.py` from this directory to check all seventeen tests in order. The [checker](joint_cert.py) uses only standard-library integer arithmetic. A [second implementation](AUDIT_JOINT_CERT.md) checks the catalogs, count domains, final hypotheses and integer combinations. It shares the row construction.

## Allowing degree two

**Theorem.** Suppose a positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension with maximum degree four. Then **at most four events of the eleven have degree four toward both tens**.

Indeed, degree one is impossible by the partition identity since the remaining size is at least ten, exceeding twice the maximum degree. Use [the joint model](joint.py) at degrees two through four, with full [partner refinement](joint_refine.py), [population](joint_population.py) and [covariance](joint_covariance.py). No screening is required. Add [the strengthening rows](joint_strength.py), [unweighted and weighted neighborhood blocks](joint_neighbors.py) and [class projections](joint_neighbor_projection.py) grouped separately by whether each degree is at least four. Use [the second frame inequality](JOINT_SPECTRAL.md#a-second-sharp-trace-bound-using-the-largest-positive-eigenvalue), [centered scalar blocks](JOINT_NEIGHBOR_CENTER.md) and the unit bounds of the twelfth test. This argument is independent of all seventeen earlier certificates.

Require the indicated number of events to be at least five. Run `python3 -B -S joint_max4.py`. The [integer certificate](joint_max4.json.gz) has 35,242 variables and 5,652 PSD blocks. It gives
$$
0\le -638650565001875872060035+18162052990797068001230<0 .
$$
The optimizer used to polish the multipliers reported a numerical error. Only the integer inequality enters the proof.

[Three-scalar capacity tests](JOINT_CAPACITY.md) retain both endpoint amplitudes and subtract a middle event with a two-element list at its exact opposite degree. These tests are available independently of the certificates above.

[Coupled simplex matrices](JOINT_SIMPLEX.md) use the same cross products with opposite signs in two Gram tests. They keep the individual events in the third context, give four exact sums from changing the marked pair, and work for any size triple.

### When low events occur only in the eleven

**Corollary.** In the maximum-four setting above, if both tens have all their degrees at least three, the number of events in the eleven with degree two in at least one direction belongs to $[1,8]$. Count a $(2,2)$ event just once.

The lower bound uses the three-or-four exclusion. For the upper bound keep the degree range two through four, applying [screening](JOINT_SCREEN.md) and removing each pair type with a degree two at a mark in a ten. Use the full joint conditions, including the two [common-neighbor inequalities](JOINT_SQUARES.md) valid under the maximum-four hypothesis, the [capacity tests](JOINT_CAPACITY.md), the [angle bounds](JOINT_ANGLES.md) without a numerical cap on the largest cosine, and the bound of four double fours just proved. The [checker](joint_low_c.py) specifies the complete ordered list. No bounds on the degree populations from the three-or-four case enter this upper bound. Requiring at least nine low events in the eleven gives, with 23,820 variables and 4,685 PSD blocks,
$$
0\le -63234858639147641168267 + 30678812341433666278780 <0 .
$$
Run `python3 -B -S joint_low_c.py` for the [integer certificate](joint_low_c.json.gz).

[Balances for the simplex matrices](JOINT_SIMPLEX_TWO.md) determine all four cross products for a two-neighbor root in a maximal extension and add projection matrices without introducing new variables.

[Energy and projected-root columns](JOINT_SIMPLEX_ENERGY.md) add products of the projected root against every multiplicity group and keep the covariance of edge amplitudes with squared overlaps.

[Signed matching matrices](JOINT_HARMONIC.md) test higher powers of common-neighbor counts against the event vectors, projected vectors and masses in the joint model. These conditions add no variables.

[Tensor tests](JOINT_TENSOR.md) take products of two positive kernels before averaging over the degree classes, using only existing pair moments.

### Four units above five when all degrees are at least three

**Theorem.** In any maximal triangle-free extension at $(10,10,11)$
with all six directional degrees at least three, let $d(x)$ be the
larger of the two degrees out of $x$. Then
$$
\boxed{\sum_{x\in A\cup B\cup C}(d(x)-5)_+\le4.}
$$
In particular at least 27 events have both degrees in $\{3,4,5\}$.
At least one event reaches five by the three-or-four exclusion.
The statement allows arbitrary probabilities, dimension and field.

Indeed every row must miss at least four columns. Otherwise all of
its neighbors in the remaining context have their own lists confined
to the same three or fewer columns. Those lists have size at least
three, so they coincide, contrary to [distinctness](MODEL.md#coverage).
Consequently only an event of a ten can reach seven and no event
can reach eight. Count all events reaching six and count those
reaching seven once more. In the average over exchanges of the tens
each ten count has multiplier two and the eleven count multiplier
one. The [checker](joint_min_three.py) takes the joint model with
lower bound three and no upper restriction beyond the context sizes.
It adds the original probability floors, [angle tests](JOINT_ANGLES.md),
[variable-degree correlation inequalities](JOINT_CORR_ANY.md) and
the explicit unit bounds on projection words, incidence entries and
common-cell products used above. There is no restriction from
the degree-three-or-four case in this upper bound.

Requiring at least five units gives a strict contradiction using
58,304 variables and 7,643 PSD matrices,
$$
0\le -287880580600388873310928+74526785791170914029670<0.
$$
Run **python3 -B -S joint_min_three.py** for the [integer
certificate](joint_min_three.json.gz). Only this arithmetic is used.
The optimizer used for the last refinement reported a numerical error.

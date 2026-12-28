# The pair filter, refinements, six remaining families and their vectors

Use the notation of [the base reconstruction](base/README.md). Every moment is an **unconditional** average with the stated indicator inside. Write $E$ for the average over the six orders of the contexts and the ten choices of root $i$ in the first, $A$. For same-context partners $j$ additionally average over the other nine. For cross partners average over all ten in $B$. Write these as $E_s,E_c$. Thus $9E_s$ and $10E_c$ **sum** over partners. Real parts of Hermitian products are taken after forming all projections. For a list of complex scalars or vectors, the averaged real Gram is PSD since its quadratic form is the average squared norm of the same real linear combination. These conventions apply to all the lists below.

## Rebuilding the allowed pairs

[pair_types.py](pair_types.py) uses Venn cells for the two marked vertices. Their ordered sizes are left only, right only and common. Unused places fill a ten-element context, excluding the roots if present. Maximality here is among cross-context edges. A completed edge can have zero amplitude.

* Each root has positive degrees $a,b$, with $a+b\le10$ because its two neighbor sets have no edges between them and satisfy Hall. This also follows from $(a-1)/9+(b-1)/9<1$. A reciprocal leaf would give $p_i<p_j<p_i$ by B4. Degrees $(1,1)$ force a reciprocal leaf by B7 and the sum bound. This explains all 44 ordered root degrees.
* For roots in $A$, a private $B$-neighbor of $i$ must have a common $C$-neighbor with $j$ by maximality. This $C$-neighbor is private to $j$ by triangle freedom. The converse is identical. Interchange the roots for the other orientation. At least one such orientation exists by B2. Two leaf roots are impossible by B4. Both roots together require room for their union in each context. The union on one side and the common set on the opposite side form a zero rectangle.
* For roots in $A,B$, adjacency is equivalent to zero common neighbors in $C$. On an edge the two $C$ lists are disjoint, and if a root is a leaf towards the other, these lists cover $C$ by B7. No reciprocal leaves are possible. On a nonedge each common witness in $C$ avoids **all** the first root's $B$-neighbors and **all** the second root's $A$-neighbors, giving two zero rectangles.
* For each zero rectangle of sizes $s,t$ apply $s\le 10-t$ and $t\le10-s$, strict if the left size is in the applicable strict Hall set. Also test the two-root union directly. No constraint of strictness is put on the disjoint lists inside a single context.

Reversal exchanges the private cells and, for cross roots, their context labels. For same roots one may also exchange $B,C$. Taking the smallest record under these operations gives exactly the orbits of the pinned frequencies. The table covers necessary local conditions. It makes no claim that every type is globally realizable.

| Strict sizes omitted from 2 through 8 | Oriented records | Orbits |
|---|---:|---:|
| All | 13,406 | 4,924 |
| 3, 7 | 9,749 | 3,637 |
| 4, 5, 6 | 10,542 | 3,934 |
| 3 through 7 | 11,893 | 4,417 |
| None | 8,657 | 3,234 |

Excluding every record with a leaf endpoint leaves 1,646 orbits. This restriction is made only for the no-leaf certificate.

### A direct proof of the additional 25 deletions

Only the leaf certificate has a counting subcertificate. Its four equations and two nonnegative rows have **exactly 25 nonzero coefficients**, all negative frequency coefficients. The following two elementary rules give the same deletions.

1. Suppose $x\in A$ has degrees $(1,9)$ towards $B,C$. Its unique $B$ neighbor has degree one to $C$ by B7. Every **non-neighbor** of $x$ in $B$ is a different vertex, hence cannot be a leaf by B4. This excludes 24 nonedge orbits. A leaf in $B$ with degrees $(1,k)$ for $2\le k\le9$ has either $k-1$ or $k$ common $C$ neighbors with $x$, giving sixteen. Degrees $(k,1)$ for the same eight values require one common neighbor and give eight more.
2. Suppose $x\in A,y\in B$ are adjacent and both have ordered degrees $(9,1)$, with the other endpoint's context first. Their unique $C$ neighbors must be distinct by triangle freedom. Each has degree one to the opposite endpoint's context by B7. These are two leaves in $C$, impossible. This excludes one edge orbit.

[arithmetic.py](arithmetic.py) requires exact agreement between the support of the six-row sum and these two rules in [pair_types.py](pair_types.py), before using the 3,209 remaining orbits. These exclusions require no numerical optimization and no chaining of other derived zeros.

## Elementary rows and partner refinements

Use $t_i=10p_i$, $\delta_i=1-9p_i$. See [the input proof](input/inputs.md) for all probability and path bounds.

* Each mass row is $t_i$ or $10\delta_i$, summed over the indicated marks. For a same-context pair with a missing private cell, at least one path order is absent. Line 75 is $90(8/45-p_i-p_j)\ge0$.
* For $m$ common neighbors on one side, their lists on the other side are distinct by B2 and lie in the $u$ places outside the roots' union. At most $\sum_{k=3}^u\binom uk$ of the lists have size at least three. Let $h$ be the remaining required count, truncated below at zero. Each of these has $\delta\ge1/15$, since degree at most two gives $t\le28/27$. Line 81 is $150(\sum\delta-h/15)$. If $u=1$, positive degree and distinctness imply $m=1$. The leaf cap gives $\delta\ge16/25$ and the row is $250(\delta-16/25)$. The code omits vacuous rows.
* Line 84 takes ten times the first leaf tangent slack and twice the second. Line 87 uses $a_d-b_dt_i$ where $a_d/b_d$ is the continuous degree bound. Line 93 is $10(1-9p_i-\sum_{j\text{ distant}}p_j)$ averaged over the root degree. The partner contribution is $9E_s[t_j 1_{\rm distant}]$.
* For fixed $i$, the number of $A$–$B$ edges equals $d_B(i)+\sum_{j\in A\setminus\{i\}}d_B(j)=\sum_{j\in B}d_A(j)$. Count $B$–$C$ edges at each end as well. These are lines 99–100, weighted by 1 or $t_i$ and the ordered root degree. Lines 102–103 subtract the count of leaf partners from one with the same weights. The last row of the leaf build is exactly the number of leaves among 30 events minus one.
* In the two grouped matrices, `refine.install` keeps slots 1 through 5, drops the state and any extra singleton, and replaces the partner columns by sums on disjoint classes. This is a congruence, hence preserves PSD. The class uses the edge flag, all common counts and the ordered degree of the partner. In the twice-projected same-context block it splits the original partition by the full partner degree before forming the sums. The two cross versions retain their original grouping. [The base reconstruction](base/rebuild.py) forms the actual vector lists and compares both triangles, including all changed columns.

## Swapping the center and a partner

Let $S_X(i)=\sum_{z\in N_X(i)}f_z$. For $j$ in the same context take $X=B,C$. For $j\in B$ take $X=C$. Use the scalar columns
$$
\sqrt{t_j},\qquad v_X=\sqrt{10}\,g_j^* S_X(i).
$$
A bucket retains the common counts, the partner degree towards the relevant contexts and the two root degrees each clipped to 3 or 4. In the Gram of these columns $x=E_\pi[\sqrt{t_j}\operatorname{Re}v_X]$, $a=E_\pi|v_X|^2$, $g=E_\pi\operatorname{Re}(\overline v_B v_C)$. Here $E_\pi$ includes the partner average and bucket indicator. The norm and mixed variables store $a/10,g/10$. Exchange of $B,C$ gives the reversed bucket. If the common count $m$ vanishes then $v_X=0$. If it is the entire degree $k$ of $j$ into $X$, then $v_X=\sqrt{t_j}$.

For $w_z=\sqrt{10}\,g_j^*f_z$ the common and private sums over neighbors of $j$ are $v_X$ and $\sqrt{t_j}-v_X$. For either list of length $l>0$ the slack is
$$
\sum|w_z|^2-\frac{|\sum w_z|^2}{l}
=\frac1l\sum_{z<z'} |w_z-w_{z'}|^2 .
$$
Each term energy equals $t_z|g_j^*g_z|^2$. Reindex at the edge $z,j$. The number of eligible $i$ for the common sum is $d_A(z)-1$ when $j\in A$, or $d_A(z)$ when $j\in B$. For the private sum it is $10-d_A(z)$ in either case. Hence the edge view has factor 10 and the endpoint view 9 or 10. The common denominator is $\operatorname{lcm}(1,\ldots,10)=2520$, including the dynamic change made by `elem.py`.

To see the last three equalities in `swapped.py`, use the following unnormalized integrands inside $E$. Each row sums over every eligible $j$.

| Statistic | After resolving the partner projection |
|---|---|
| $9E_s\lvert v_B\rvert^2$ | $10\|P_A S_B(i)\|^2-t_i$ |
| $9E_s\operatorname{Re}(\overline v_B v_C)$ | $10\operatorname{Re}(S_B(i)^*P_A S_C(i))-t_i$ |
| $10E_c\lvert v_C\rvert^2$ | $10\|P_B S_C(i)\|^2$ |

The subtractions remove $j=i$, whose expectation is one. Expand both sums $S$ in each right side. A diagonal event $z$ contributes $d_A(z)t_z\|P_J g_z\|^2$ after rerooting, with $J=A$ or $B$ the partner context. Each ordered off-diagonal pair $z,w$ contributes $10\operatorname{Re}(f_w^*P_J f_z)$ once per common $A$ neighbor. The new partner factor is nine on the first and third rows and ten on the second. On the second row there is no diagonal and a common neighbor forces a nonedge. This gives all the coefficients, including the two different diagonal degrees.

For `swapped_twice.py` take root degree towards $X$ first and towards $Y$ second. Use $\sqrt{10}$ times
$$
P_Y S_X(i),\quad P_Y P_X f_i,\quad \sum_{j\in H} f_j .
$$
Here $H$ ranges over groups of $Y$ non-neighbors by common $X$ count and $j$'s degree to $X$ capped at four. The last columns are orthogonal. Their entries with the first two are the pair sums in the reversed order of the root degree. The leading diagonal expands as $10\sum_{z\sim i, z\in X}\operatorname{Re}(S_X(i)^*P_Y f_z)$. Summing this first diagonal over degrees gives exactly the third row of the table after exchanging labels.

## Covariance over paths

For each root let $k=d_B(i),l=d_C(i),t=t_i$. For contacts $y\in B,z\in C$ put
$$
q_y=10 f_y^* f_i,\qquad r_z=10 f_z^* f_i,\qquad
Z=\sum_y t_y |g_y^* g_i|^2,\qquad W=\sum_y |q_y|^2=tZ.
$$
Both $\sum_y q_y$ and $\sum_z r_z$ equal $t$. On an edge use the scalar Gram list $1,q_y$ and the slack $(a_d-b_dt)t_y|g_y^*g_i|^2$. Twice the marked-energy variable represents the averaged $|q_y|^2$. The next slacks are
$$
kW-t^2=\sum_{y<y'}|q_y-q_{y'}|^2,\qquad
a_d(kZ-t)-b_d(kW-t^2)=(a_d-b_dt)(kZ-t).
$$
Here $kZ-t\ge0$ follows by dividing the first identity by $t>0$.

For each path $y,i,z$ use the scalar Gram list $1,q_y+r_z,t$. The endpoints are nonadjacent. Buckets keep their unordered pair of degrees with components capped at four, and the number $m$ of common centers. The first row counts $m$, the two inner products against the sum of those centers' $f_i$, and their total $t$. This endpoint view has factor ten. For the other three entries the stored variables carry a factor $1/100$. Summing the bottom square over all paths at a center gives
$$
\begin{pmatrix}
lW+k\sum_z|r_z|^2+2t^2 &(l+k)t^2\\
(l+k)t^2 &klt^2
\end{pmatrix}.
$$
Exchange $B,C$ in the second summands to obtain the prescribed totals $2E(lW+t^2)$ and $2E(lt^2)$ in the first row. The last residual matrix in `pathcov.py` is therefore the Gram of two zero vectors for an actual realization. No assumption of equal probability is used.

## Wedges

Use edge scalars $1,t_i,t_j,z_{ij}$ with $z_{ij}=|g_i^*g_j|^2$. The fourth power stored is $z_{ij}^2$, and the two directed second-mass coordinates store $t_i^2/2,t_j^2/2$ inside that edge average. The three scalar slacks are $t_i(10-9t_i),t_j(10-9t_j),z_{ij}(1-z_{ij})$. The sum of $t_i^2$ over incident $B$ edges is $d_B(i)t_i^2$.

At a center group the endpoints on each side by their degree towards the center first. Use five cases in order, first component at most two, second component at most two, $(3,3)$, first component three, and everything else. For each group $H$ put $Z_H=\sum_{j\in H}z_{ij}$. The root matrix is the scalar Gram of $1,t_i$ and all $Z_H$ from both sides. The intra- and inter-context products $Z_H Z_K$ are nonnegative, and summing them gives the square or mixed product of the full side totals. The other slacks are
$$
Z_H(1-\sum_K Z_K),\qquad
Z_H^2-\sum_{j\in H}z_{ij}^2=\sum_{j\ne k\in H}z_{ij}z_{ik}.
$$
The first uses Bessel on the union of the two mutually orthogonal sets of neighbors.

For each pair of endpoints with $m>0$ common centers take $w_r=(g_i^*g_r)(g_r^*g_j)$ on those centers. The endpoint norm variable represents $|\sum_r w_r|^2$. Grouping by the two endpoint classes, the sum of $|w_r|^2$ is the product of the two grouped intensity sums at the center, removing the diagonal $\sum z^2$ for the same group on the same side. The last wedge slack is the sum of
$$
\sum_r|w_r|^2-\frac1m|\sum_r w_r|^2
=\frac1m\sum_{r<s}|w_r-w_s|^2
$$
times the common denominator. The endpoint view multiplies its pair averages by nine or ten. When every nonempty path set has one center this is an identity, also true for an empty bucket.

## Four-cycle cancellation

Here is a short proof of both signs in `fastcancel.py` line 55. Take two distinct roots $i,j$ in $A$ and restrict their coordinate columns $a=(g_r^*g_i)_r$, $b=(g_r^*g_j)_r$ to the common $B$ neighbors. Their two-column Gram $G$ is between zero and $I$ by Bessel. Write
$$
D=\sum_r|a_r b_r|^2-|a^* b|^2 .
$$
For $m\le1$ it is zero. For any $m$, expansion of the symmetric tensor gives
$$
\det G-2D=\sum_{r<s}|a_r b_s+a_s b_r|^2 .
$$
Since both eigenvalues of $G$ are in $[0,1]$, $G-(\det G)I$ is PSD. The eight other probabilities give $p_i+p_j\ge1/9$. Thus with $x=(\sqrt{p_i},\pm\sqrt{p_j})$ one has the explicit slack
$$
9\|\sqrt{p_i}a\pm\sqrt{p_j}b\|^2-2D
=9x^*(G-(\det G)I)x+(9(p_i+p_j)-1)\det G+\sum_{r<s}|a_r b_s+a_s b_r|^2 .
$$
Each term is nonnegative. The first term can equally be evaluated in the two eigenvectors, with weights $9\lambda_1(1-\lambda_2)$ and $9\lambda_2(1-\lambda_1)$.

For an ordered class pair, `z` in the encoder is $18 E_s D$, using the wedge reindexing. The expression `g ± 2 P` is $10 E_s\|\sqrt{p_i}a\pm\sqrt{p_j}b\|^2$ restricted to $m\ge2$ by endpoint exchange. Therefore line 55 is 90 times the restricted averaged slack above. No lower bound on an individual event probability is needed. Line 58 is excluded.

## Exact comparison

[middle.py](middle.py) reconstructs the six families from the base pair atoms. It compares multisets of integer forms and full matrices. The leaf version contributes 430 equalities, 14,841 inequalities and 2,475 matrices (29,264 entries). Removing the one final leaf inequality gives the no-leaf version. [identities.py](identities.py) checks the scalar expansions separately.

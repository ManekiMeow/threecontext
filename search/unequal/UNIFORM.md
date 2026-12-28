# A degree obstruction in the uniform 31-event problem

**Result.** Suppose $A,B,C$ have sizes $10,10,11$ and probabilities $1/10,1/10,1/11$ respectively within each context. Use the actual nonzero overlaps, or any triangle-free extension. Then **at least two of the 22 degrees from $C$ into the two tens must be two or five**. These degrees count directions separately, so a single event can contribute twice. This holds for real and complex realizations in any dimension.

In a ten-event context $X$, record the degree into the other ten first and the degree into $C$ second. Write $n_{ij}(X)$ for the number of events of type $(i,j)$. Put $P_X=|\{c\in C:d_X(c)\in\{2,5\}\}|$. In fact
$$
P_A+P_B\ \ge\ 2+\sum_{X=A,B}\left[2n_{35}(X)+n_{44}(X)
                  +\max(0,n_{34}(X)-n_{43}(X))\right]. \tag{1}
$$
This strengthens a count based on [Theorem 3.28a](../../exclusions/15-uniform-exclusion.md). Only small local certificates are needed. No fourth-order global moment or spectral bound is assumed.

## Double pairs in a ten

In $A$ join two distinct events when their common counts $m,n$ in $B,C$ are both at least two. Call this graph $D_A$. The [two-event test](MODEL.md) has the following consequences.

1. The possible types are $(3,3),(3,4),(3,5),(4,3),(4,4)$. Each degree out of $C$ is in $\{2,3,4,5\}$ by the same reciprocal test.
2. The common counts cannot both vanish. An edge of $D_A$ has counts $(2,2)$ and endpoint types $((3,4),(4,3))$, $((3,4),(4,4))$ or $((4,4),(4,4))$, in either order.

Although the larger pair catalogue also uses maximality, these tests in a ten hold without it. [fans.py](fans.py) checks that the 235 oriented same-ten profiles produced without any maximality or minimality assumptions are covered by the catalogue in the order $(10,10,11)$. The local certificates for those profiles use only the marked events, cells and projections. All filtering subsequent to the pair test uses only these same-ten data. The argument applies to $B$ as well.

**Structure of $D_A$.** Every path on three distinct vertices consists entirely of type $(4,4)$, and the maximum degree is at most two. A path need not be induced. Thus the edges of type $((3,4),(4,3))$ form a matching. All remaining edges contain a $(4,4)$ vertex, and every edge with exactly one such endpoint is an isolated edge. Hence
$$
|E(D_A)|\le n_{44}(A)+\min(n_{34}(A),n_{43}(A)). \tag{2}
$$

To prove the structure, take a center with two or three distinct neighbors in $D_A$. Mark those $k=3$ or $4$ events in $A$, starting with the center. In each of $B,C$ group the events by the exact subset of marked neighbors. For each nonempty mask $M$, let $x_M$ be its size and $S_M$ the sum of its weighted event vectors. The following is the entire local model used after the pair test.

* Take ten times the real Gram matrix of $\psi$, the $k$ marked $f_i$ and the $S_M$ in both contexts. Omit empty cells. The marked block is the identity and the state entries against the marks are one.
* The diagonal and state product of a cell in a size $b$ context both equal $10x_M/b$. Distinct cells of that context are orthogonal. Cells on opposite sides are orthogonal if their masks intersect.
* The product with a mark outside the mask vanishes. For each mark the scaled products with all cells of each side sum to one. The omitted zero mask would contribute zero.

All remaining products are free with magnitude at most ten. The integer residual check of [MODEL.md](MODEL.md) applies directly.

For $k=3$ let the three degrees on one side be $d,e,f$ with $h$ neighbors common to the two outer vertices. Take $t$ common to all three. The two pairs involving the center have common count two. Thus the seven exact mask sizes in increasing binary order, with the center in the low bit, are
$$
(d-4+t,\ e-2-h+t,\ 2-t,\ f-2-h+t,\ 2-t,\ h-t,\ t).
$$
Use $t=0,1,2$ and require nonnegative sizes fitting the context. Taking every pair type surviving the two-event test gives 93 cases after ordering the two outer degree pairs. The [certificates](fans.json.gz) exclude 88. In the remaining five all three types are $(4,4)$. The outer pair shares the same number $h$ on each side, and the triples of counts $(h,t_B,t_C)$ are
$$
(1,1,1),\ (1,0,1),\ (1,1,0),\ (2,1,2),\ (2,2,1).
$$

For $k=4$, each of the three outer pairs has one of those five triples. Permuting the three outer vertices induces every permutation of the three outer pairs, so take the triples in sorted order. In each context choose the numbers meeting all four and meeting just the three outer marks from $0,1,2$ independently. These ranges suffice since every pair intersection has size at most two. They determine every other mask. For an outer pair, the count meeting also the center and missing the last vertex is $t$ minus the all-four count. The count meeting just the pair is $h-t$ minus the outer-only triple count. Subtract larger masks from each remaining pair count of two and each singleton degree of four. Requiring nonnegative sizes fitting both contexts leaves 28 cases. All 28 have strict integer contradictions. This proves (2).

## Counting

Write $u=|E(A,B)|-30$, $v=|E(A,C)|-30$, $w=|E(B,C)|-30$. Consider
$$
L_A=\sum_{\{i,j\}\subset A}(m_{ij}-1)(n_{ij}-1).
$$
Only edges of $D_A$ can contribute positively, and they contribute one. For each pair $b,c$ in $B,C$ let $h_{bc}$ count common neighbors in $A$. It vanishes on edges. Double counting and $\binom h2\ge h-1$ on nonedges give
$$
\begin{aligned}
\sum mn &= \sum_{b,c}\binom{h_{bc}}2
 \ge \sum_{i\in A}d_B(i)d_C(i)-(110-|E(B,C)|) \\
 &= 10+3(u+v)+n_{44}(A)+w .
\end{aligned}
$$
Here $(d_B-3)(d_C-3)$ is the indicator of type $(4,4)$. Also
$$
\sum m=30+3u,\qquad
\sum n=24+3v+P_A
$$
by summing $\binom d2=3d-6+1_{d\in\{2,5\}}$ over the opposite context. Consequently
$$
1+w+n_{44}(A)-P_A\le L_A\le n_{44}(A)+\min(n_{34}(A),n_{43}(A)).
$$
Exchange $A,B$ to get the second inequality with $v$ in place of $w$. Add them and use $v=n_{34}(A)+2n_{35}(A)+n_{44}(A)$ and the corresponding expression for $w$. This proves (1).

Run `python3 -B -S fans.py`. The checker regenerates the pair and mask choices, reads the integer factors, and requires one strict contradiction per excluded case. No solver is used for verification. The result leaves open uniform supports with sufficiently many exceptional degrees and general nonuniform weights.

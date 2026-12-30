# A joint test for completing mixed bases

**Proposition (computer-assisted).** Suppose $w$ is a ray of one of four disjoint orthonormal bases and sees four rays in a second basis and five in a third. There is a KS colouring through $w$. The dimension and the remaining support are unrestricted.

Together with [the two-support test](double4.md) and [the three-coordinate test](three_chain.md), this forces the sum of any two transition supports at a ray of a four-cover KS union to be **at least ten**.

The additional test here uses one real symmetric matrix per basis. It applies to arbitrary sizes. In particular it takes account of zero-weight rays shared by different completions.

## The selected bases

As in [the two-support test](double4.md), let $A,B,C$ be the rays seeing the unit vector $w$ in the first three covers. The fourth cover contains $w$. Here $|A|=4$, $|B|=5$. We use $A,B$ also for indicator rows on $A\cup B$. Put $f_x=P_xw$ and $f(s)=\sum_{x\in s}f_x$. The bipartite graph $L$ on $A,B$ records nonzero overlaps. It has no isolated vertices or isolated edges.

For an actual contained basis missing $w$, retain the positive rays, written $s\cup K_s$ with $s\subseteq A\cup B$ and $K_s\subseteq C$. Then $s$ contains no edge. For $c\in C$ let $m_c$ be the set of its neighbours in $A\cup B$. With $h_s(m)=1_{s\cap m\ne\varnothing}$,
$$
 K_s=\{c:h_s(m_c)=0\},\qquad
 f(s)=\sum_{c\in C}h_s(m_c) f_c .
$$
A compatible triple consists of $c\in C$ and an edge $e$ of $L$ with $e\subseteq m_c$. It hits this basis exactly when $h_s(e)=h_s(m_c)$.

Assume no colouring through $w$ exists. Choose an inclusion-minimal list of these actual bases whose rows exclude every compatible triple. Append their rows after the two full rows $A,B$, obtaining a matrix $R$. These rows together are independent. Indeed $h_s(e)$ is linear in the row indicator, and $h_s(m_c)$ is the coefficient of $f_c$ in $f(s)$, so a dependent nonfull row would be redundant. There are at most seven selected mixed bases. Rows with $s$ empty or equal to $A$ or $B$ are automatic.

For each possible mask $m$ let $h(m)$ list the row hits, including both full rows, and set
$$
 U_m=\{v\in\mathbb R^9:\operatorname{supp}v\subseteq m,\quad Rv=h(m)\,(Av)\}.
$$
The first test uses exactly the [Gram separation argument](double4.md) with nine coordinates. The real Gram matrix $M$ of the $f_x$, $x\in A\cup B$, is in the span of $ee^T$ for edge indicators $e$. It is a nonzero sum of positive semidefinite matrices with ranges in $\ker R$ and the $U_{m_c}$. Thus a symmetric matrix vanishing as a quadratic form on the edge indicators and positive definite on each indicated subspace gives a contradiction.

## Simultaneous completion

Index all four covers and the selected mixed bases by $j$. For any unit ray $z$ of the union define
$$
 v_z=(\langle z,f_x\rangle)_{x\in A\cup B},\qquad
 G_z=\operatorname{Re}(v_zv_z^*),\qquad
 J_z=\{j:z\text{ belongs to basis }j\}.
$$
Every $G_z$ is real positive semidefinite. For every $j$ the resolution of the identity gives the same matrix
$$
 \sum_{z:j\in J_z}G_z=M .
$$

Assign each ray a real subspace $V_z$ containing the real and imaginary parts of $v_z$. All assignments in the following list use real indicator vectors. The notation $e$ for an edge also denotes its indicator.

* For $z\in A\cup B$, take the span of the edges incident with $z$. Its own coordinate equals the sum over its neighbours since $Av_z=Bv_z=\langle z,w\rangle$, and other coordinates vanish. It lies in its cover and the selected bases with $z\in s$.
* For $z=w$, take $\{v:Av=Bv\}$. The checker uses the edge indicators of a spanning tree of the complete bipartite graph. They are independent by leaf removal, and the space has dimension eight. Only the fourth cover contains $w$ in this list.
* For $z\in C$, take $U_{m_z}$. This follows from the equations for $f(s)$. Besides its cover, $z$ belongs precisely to the selected bases with $h_s(m_z)=0$.
* Every remaining ray has $Av_z=Bv_z=0$. Consider every choice of its cover and every subset of selected bases that could contain it. Set to zero all coordinates in the selected rows of that subset by orthogonality. For the first cover also zero the $A$ coordinates, and for the second cover zero the $B$ coordinates. For the third cover impose $Rv_z=0$ since **every** $f(s)$ lies in $\operatorname{span} C$. These homogeneous conditions define the subspace for this choice. We can include choices that do not actually occur.

The joint certificate is a list of symmetric integer matrices $T_j$ satisfying
$$
 \sum_j T_j=0,\qquad
 \sum_{j\in J_z} T_j\ \text{positive definite on }V_z
$$
for every allowed membership and subspace in the list. This is impossible in a realization, since
$$
 0=\sum_j\operatorname{tr}(T_jM)
 =\sum_z\operatorname{tr}\left(\left(\sum_{j\in J_z} T_j\right)G_z\right)>0 .
$$
The strict inequality follows because the range of $G_z$ lies in $V_z$ and at least one $G_z$ is nonzero. This argument requires a single $G_z$ on all bases containing $z$, including for rays perpendicular to $w$.

## Exhaustion

The [checker](four_five.cpp) enumerates the five nonempty neighbourhoods in $A$ in increasing order and keeps the least tuple under permutations of $A$ and sorting. It rejects graphs with isolated vertices or isolated edges. Independent nonfull rows are sorted by size and then by bit mask. We require each prefix to be lexicographically least under all graph automorphisms preserving the two parts. Indeed if an automorphism improved the first $k$ rows after sorting, the first $k$ rows of the sorted image of the whole list would be at least as good, contradicting minimality.

The mask tests from [the two-support proof](double4.md) apply unchanged. Constants zero and one are represented by 0 and 511, with 511 excluded from the one-coordinate difference test. For a selected row $t$, minimality requires a witness $(e,m)$ missed only by $t$. As in [the three-coordinate test](three_chain.md), $e\subseteq m$, the edge misses $t$, the mask meets $t$, and the mask misses every other row missing $e$. This test applies throughout the search.

For a prefix ending with row $t$, consider a mask $m$ containing edge $e$ with no current row that meets $m$ and misses $e$. Some later row $v$ must meet $m$ and miss $e$. Require at least one such $v$ passing the pairwise tests with $t$ and the full rows on $m$. Otherwise remove $m$ for all extensions. The checker precomputes this condition in `blocked`. For a final list the needed row must already be present. In both separation tests one can skip $U_m$ if $m\subseteq m'$ has the same row hits as a mask $m'$ already checked. Indeed $U_m\subseteq U_{m'}$ and the basis memberships agree.

All decisions use exact arithmetic. Quotient minors are bounded by $7^{7/2}$ by Hadamard, below the prime 32749. The first test uses integer leading minors. For the second test, the search proposes matrices and the checker rounds all but the last to integers, setting the last to minus their sum. To test a restriction of size $r$, require a positive first pivot, take its Schur complement with each division truncated toward zero, and subtract $r$ from each remaining diagonal. This gives a lower bound in the positive semidefinite order. The symmetric rounding error has absolute row sums below $r$. Continue recursively, which certifies strict positivity of the original restriction.

The integer subspace bases have entries bounded by 1000, checked during elimination. In the joint test the first matrices have entries bounded by $10^8$, and there are at most eleven matrices including the last. Thus the initial integer restrictions have entries bounded by $9^2\cdot1000^2\cdot20\cdot10^8<2^{60}$. Subsequent entries are checked against $2^{60}$ and the intermediate products fit signed 128-bit integers.

Run from the repository root with a C++20 compiler supporting 128-bit integers.

~~~sh
g++ -O3 -march=native -std=c++20 ks/four_five.cpp -o /tmp/four_five && /tmp/four_five
~~~

The run visits 591 bipartite graphs and 87,560,633 row families.
Of 39,393,860 families reaching the separator test, 335 need the joint
test in the reference run. All are excluded. The number needing the
second test can depend on floating-point search heuristics. The integer
verification is required for every separation.

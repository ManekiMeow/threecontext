# A 33-ray minimum for arbitrary phases

The convention is the traditional 010 rule. A colouring selects an independent set in the
orthogonality graph meeting each triangle. A basis is a triangle of rays actually present. All the
arguments below work over the complex numbers, with the Hermitian inner product.

**Theorem 8.1.** Suppose some orthonormal coordinates make every ray with three nonzero entries
have equal absolute values on those entries. Then a KS set has at least **33 rays**. At 33 it
is Cabello's configuration up to rephasing the coordinates, permuting them and rescaling rays.
Coordinates on the two-coordinate rays can have arbitrary magnitudes.

**Corollary 8.2.** In the grid of zero and the $N$th roots of unity, KS sets exist exactly when
$6\mid N$. For every such $N$ the minimum is 33. The number of minimum subsets in the labelled
grid of **rays**, before quotienting by symmetries, is

$$
3(N/6)^2.
$$

This gives 3, 12, 27 and 48 for $N=6,12,18,24$. Kernaghan proved the existence criterion and
reported the minimum for $N=6$. Donahue reports finite certificates through $N=24$ and asks
whether 33 holds for every multiple of six. The argument here is uniform in $N$. The upper bound
is Cabello's 33-ray, 14-basis example.
[Cabello](https://arxiv.org/abs/2508.07335) ·
[Kernaghan, § on roots of unity](https://github.com/michaelkernaghan/contextuality/blob/main/paper/v12_s5_roots.tex) ·
[Donahue, § on coordinate pools](https://github.com/0thernes/kochen-specker-extremal-lab/blob/main/paper/ks-minimum.md)

## A graph obstruction without any magnitude hypothesis

**Theorem 8.3.** In the orthogonality graph of any KS set on at most 32 rays, take **any**
triangle $T$. Let $D$ consist of the vertices outside $T$ having a neighbour in $T$, and let $U$
consist of the rest. Then at least one of the following occurs.

* There is a triangle with one vertex in $D$ and two in $U$.
* The graph induced on $U$ contains an induced three-vertex path.

In particular, a construction consisting of an axis basis, bases through its axes, and mutually
disconnected exterior triangles cannot beat 31, even if the axes have unequal numbers of bases,
the exterior bases have arbitrary orientations, and all allowed extra edges from $D$ to $U$
are used. This is a necessary graph condition on realizable sets. The proof uses dimension three.

### Reduction to two families of binary choices

Assume both alternatives fail. Use $T$ as the coordinate axes. Each vertex of $D$ is a ray in one
coordinate plane with two nonzero entries. Different such planes cannot supply an orthogonal
pair, since the supports intersect in one coordinate. Within each plane orthogonality is a
matching. The hypothesis on $U$ makes it a union of cliques, each of size at most three. Discard
rays in no triangle by colouring them zero. We are left with $k_i$ pairs in the plane normal
to axis $i$, and $f$ disjoint exterior bases on $U$. In particular

$$
3+2(k_1+k_2+k_3)+3f\le32.
$$

Select one axis. Its normal plane is set to zero. The other two planes are active, requiring one
selection per pair. Any two planes can be made active. Once those choices are fixed, each
exterior basis must have at least one available ray. All available choices in different exterior
bases are compatible.

Each exterior ray asks for at most one binary value per active plane. Its projection into that
plane must be parallel to the selected member if it is parallel to either member of a pair.
Otherwise the ray poses no restriction in that plane. Within one exterior basis the requests in
a plane use **different** pairs. Indeed the three projected rays are pairwise nonorthogonal
(their inner products cancel the nonzero omitted-coordinate terms) and pairwise nonparallel
(the complementary minor of a unitary matrix is nonzero when the omitted entry is nonzero).

If one active plane is empty there is always a solution. In the other plane take a generic
traceless Hermitian matrix $H$, choosing the member of each pair with positive expectation.
For each projected basis the three unnormalized expectations sum to $\operatorname{tr}H=0$
by Parseval. At least one is positive and its ray is available. The finitely many zero
expectations can be avoided by a generic choice. The case of two empty planes is immediate.

### Counting conflicts

Activate the two smallest planes, of sizes $a\le b$ in pairs. Put $K=k_1+k_2+k_3$.
Independent fair choices on the pairs make the three availability events in any one exterior
basis independent. An option with zero, one or two requests fails with probability $0,1/2,3/4$
respectively. With $r=\min(a,3)+\min(b,3)$ the probability that a given basis fails is at most

| $r$ | at most 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| failure bound | 0 | $1/8$ | $3/16$ | $9/32$ | $27/64$ |

The union bound proves colourability whenever $f$ times the entry is below one. Since
$K\le\lfloor(29-3f)/2\rfloor$ and $a+b\le\lfloor 2K/3\rfloor$, the only cases needing attention
are $f=3,(a,b)=(3,3)$ and $f=4,(a,b)=(2,3)$. Indeed $f\le2$ always works, and at
$f=5,6,\ge7$ we have $a+b\le4,3,2$ respectively. The same calculation works for $f\le3$
when the ray budget is **33**, since then $K\le10$ at $f=3$.

### Balancing three pairs

In a plane of three pairs, if an exterior basis requests all three, name its requested members
the plus signs. Every other basis requesting all three uses either the same signs or their
simultaneous opposites. To see this, write $P_j$ for the unit projectors on the plus members.
The three matrices $P_j-I/2$ have a positive linear dependence, with coefficients the squared
projection norms of the first basis, by Parseval. They are pairwise nonproportional because the
pairs are distinct. Hence their dependence is unique up to scale. Flipping one member changes
the sign of its matrix, proving the assertion. If there is no complete request, use arbitrary signs.

Choose a uniformly random sign string with one sign appearing once and the other twice. A
complete request now allows a uniformly random singleton or a uniformly random doubleton of
the three options, each type with probability $1/2$. Against a fixed allowed set of size
$1,2,3$ on the other side the probabilities of no intersection are $1/2,1/6,0$.

* For $(2,3)$ choose the first plane by independent coins, the second by this balanced rule.
  A complete request on the second plane therefore fails with probability at most
  $(1/4)(1/2)+(1/2)(1/6)=5/24$. For an incomplete request on both sides, a failure requires
  one option blocked solely by each plane, with joint probability $1/4$ at most. If the
  requests do not cover the three options, failure is impossible. Otherwise the third option
  still has positive probability to survive conditional on the two blocks. In a balanced
  three-bit string either value of a second bit is possible after fixing one. Thus the bound
  is strictly below $1/4$, enough for four bases.
* For $(3,3)$ balance both planes independently. Two complete requests fail with probability
  $1/3$. Two incomplete requests fail with probability at most $1/4$ as above. With only one
  complete request, the incomplete side always allows at least one option and allows just one
  with probability at most $1/3$ (two specified bits of a balanced string). The failure
  probability is at most $(1/3)(1/2)+(2/3)(1/6)=5/18$. Hence three bases work unless all
  requests are complete.

For three complete requests put the bases into four cells according to their two signs. In each
plane we can prescribe which sign gets a singleton and its index. The cell of two singletons
requires the two indices to match under the basis's permutation of the three options. The
opposite cell always works, and each other basis forbids one match. If an empty cell has an
occupied opposite, make the empty cell the two-singleton cell. At most two matches are forbidden,
so after choosing one index we can choose the other. The only other distribution of three bases
has two opposite occupied cells, one containing just one basis. Make that basis the two-singleton
cell and match its indices. This closes the last case and proves Theorem 8.3.

## The phase argument and equality

Let $\omega=\exp(2\pi i/3)$. The only full-support rays orthogonal to $(1,u,v)$ with
$|u|=|v|=1$ among such rays are $(1,u\omega,v\omega^{-1})$ and
$(1,u\omega^{-1},v\omega)$. This follows from the equilateral triangle formed by three unit
complex numbers summing to zero. The two partners are orthogonal and their common perpendicular
is the original ray. Thus the exterior is a union of disjoint cliques and there is no mixed
triangle. Two plane rays cannot complete a triangle with a full-support ray either.

Pass to a vertex-minimal KS subset. All three axes must occur. With no axis, only disjoint
exterior bases remain after discarding rays outside bases. With one or two axes, selecting
one present axis leaves at most one active plane, since each pair needs its normal axis in order
to belong to a basis. Apply the one-plane argument above. Hence Theorem 8.3 gives the lower
bound of 33.

At 33 rays write $K,f$ as before. We have $2K+3f=30$ and $f\ge4$ by the counting argument.
On any plane, only ratios of modulus one can constrain an exterior ray. Group its pairs
$(1,\pm u)$ by the coset of $u$ modulo $\mu_6$, the sixth roots of unity. Each group has up
to three pairs, labelled by $u\omega^j$ up to sign. In one exterior basis the three ratios on
any plane use all three indices with the same sign.

If two planes both have only incomplete groups, activate them. In each group of two pairs
select opposite signs, and in a group of one select either sign. Every exterior basis loses at
most one option per plane, so is hit. Thus two planes each need a complete group, and the third
needs at least one pair by the one-plane argument. This gives $K\ge7$, hence $f\le5$. The count
forces $f=4,K=9$. If the third plane has no complete group, activate it with another plane.
As just shown, each basis retains at least two options on the incomplete plane. On the other
plane extend each group to three pairs for the choice, then ignore any fictitious pairs. A
balanced choice misses a fixed doubleton with probability at most $1/6$. Four bases cannot
exhaust this probability budget. Thus **each plane has exactly one complete group**.

Every exterior basis must request all three pairs on each plane. A basis using a different
coset on one plane has no requests there. Activate that plane with either other. This basis
is automatically satisfied by balanced choices, and the other three are handled by the
three-basis argument, using arbitrary fictitious completions of empty requests with the
same three indices. This would give a colouring.

Rephase coordinates so the groups in planes $12,13$ have ratios $\mu_6$. The group in $23$
is then the same by taking ratios. All exterior bases take the form

$$
B_{\epsilon,\eta,w}=\{(1,\epsilon\omega^i,\eta\omega^j): i+j=w\bmod3\},
\qquad \epsilon,\eta\in\{+1,-1\}.
$$

With axis 1 selected the four cells are $(\epsilon,\eta)$. Changing the selected axis replaces
the two signs by $(\epsilon,\epsilon\eta)$ or $(\eta,\epsilon\eta)$ and keeps the index sum $w$
since $j-2i=i+j\bmod3$. Thus any two different cells can be made opposite. If a cell is empty,
make a cell of size at least two its opposite. At most two mixed matches are forbidden, giving a
colouring as before. So there is exactly one basis per cell.

If any index sum occurs just once, make that cell the two-singleton cell and set the singleton
indices to add to that sum. Both mixed cells then work. If the sums occur twice each, make
the two equal cells opposite and use the same choice. Hence all four sums must agree. A
coordinate phase sets their common value to zero.

Conversely, for four cells with the same sum, choose any axis. In each active plane one
of the two signs is allowed on at most one index. To meet the basis for those two signs,
each must be allowed on one index and their sum must match. Flipping just one sign now
gives a basis with no allowed option. This proves uncolourability and identifies the equality
configuration with Cabello's set. The argument includes choices constant on all three pairs.

For the grid corollary the two initial plane cosets can be chosen independently in
$\mu_N/\mu_6$, fixing the third. For fixed representatives there are three distinct common
sums $w$. Changing representatives only permutes these choices. Conversely, if $N$ is odd
there are no antipodal plane pairs. If $3\nmid N$ there are no exterior bases. Either case
admits a colouring. This proves Corollary 8.2.

**Corollary 8.4.** For $6\mid N$, adjoining the missing third rays of **all** orthogonal
pairs of the grid in one simultaneous step leaves the minimum and the minimizers unchanged.

*Proof.* The only new completions come from a full-support ray $s$ and a two-coordinate
ray perpendicular to it. They have the form $L_i(s)$ of [§10](corners.md), obtained by
multiplying coordinate $i$ by $-2$. Each has just its two defining neighbours in the grid.
Indeed the terms of moduli $2,1,1$ determine the unique full-support neighbour by equality
in the triangle inequality, and only the two equal magnitudes can cancel on smaller support.

Two new rays cannot be perpendicular. For equal heavy coordinates one term dominates.
For distinct heavy coordinates vanishing would require $2u+2v+w=0$ for roots of unity.
Taking squared moduli gives $u/v+v/u=-7/4$, impossible since a rational algebraic
integer must be an integer. Thus each new vertex has degree two and can be coloured last.

## Implication for constructions

For a sub-31 attempt the graph test costs only a neighbourhood and triangle inspection at
each basis. In the stored 31-ray integer example the coordinate basis has 3, 3 and 2 other
bases through its axes. Its remaining eight bases each contain a plane ray and two exterior
rays. This is one way the known example evades the theorem. Changing only phases in the
Cabello construction can never produce that incidence pattern.
[Stored configuration](found_sets.json) · [Exact checks](check_structure.py)

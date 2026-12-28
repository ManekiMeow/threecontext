# Signed matching tests for pairs of neighbourhoods

[Implementation](joint_harmonic.py), [exact entry checks](control_harmonic.py).
Use a triangle-free extension and any ordered sizes $a,b,c$. The following
tests keep information about the entire overlap count of two neighbour
lists. They introduce no scalar variables. They hold for positive events in
every dimension over both fields and do not require maximality.

## Matching labels

For a subset $S$ of a ground set of size $n$, form a real vector $v_j(S)$
indexed by unordered matchings of $j$ disjoint pairs. Orient each pair once
in any fixed way. Its coordinate at a matching is
$$
\prod_{(u,v)\text{ in the matching}}(1_S(u)-1_S(v)).
$$
The empty matching gives the constant one. For sets $S,T$ of sizes $d,e$
with $h$ elements in common, the inner product is
$$
K_j(n,d,e,h)=\sum_{r=0}^j(-1)^{j-r}
\binom hr\binom{n-d-e+h}r r!
\binom{d-h}{j-r}\binom{e-h}{j-r}(j-r)!.
$$
Every contributing pair must cross both cuts. The $r$ pairs joining
the intersection to the outside of the union have positive product.
The others connect the two private parts and have negative product.
Each selected pair of endpoint sets can be matched by any bijection.
Thus $K_1=nh-de$, and the second and higher tests use new polynomials
of the intersection size.

## Matrices on physical events

Take both $A$ and $C$ as sources with $B$ as target. For a source event
$i$, denote the other source by $Y$, and put $S_i=N_B(i)$, $T_i=N_Y(i)$.
Use the five columns
$$
\Phi_i=\left(\psi,f_i,\sum_{z\in S_i}f_z,\sum_{z\in T_i} f_z,P_B f_i\right),
\qquad t_i=10p_i .
$$
Group by source, optionally also by the first degree or both degrees.
For each group $U$ take the two lists
$$
\sum_{i\in U} v_j(S_i)\otimes\Phi_i,\qquad
\sum_{i\in U} v_j(S_i)\otimes(1,t_i).
$$
Use a separate Gram for each kind of list, including all groups.
Here the last pair gives two scalar columns. For a second level $l>0$
one may insert the tensor factor $v_l(T_i)$ in both sums, restricting
to one source at a time. This retains the product of the two kernels
in the entries. Take ten times the averaged real Gram in each case.

All entries follow from the two-root data. For distinct marks use
the same physical orders, terminal products and sample counts as in
[the endpoint calculation](JOINT_TERMINAL_PROJECTION.md). The scalar
entries use the [pair products](JOINT_SPECTRAL.md). For repeated
marks use the corresponding one-root moments with multiplier $a$ or
$c$. The code forms one symmetric triangle, since the reversed inner
products give the other one.

## Removing a distinguished endpoint

Fix $z\in B$ and sum only over events incident to $z$. Replace the
label by $v_j(S_i\setminus\{z\})$ on the remaining $b-1$ elements.
Use first the projections of the first two columns of $\Phi_i$ onto
$z$, and separately the projections of all five onto its orthogonal
complement. Sum the Grams over $z$.

For a pair of source events with intersection $L$ of size $h>0$
the common factor is now $K_j(b-1,d-1,e-1,h-1)$. Write $G$ for
the ordinary table of column products and $P$ for the table after
projecting both lists onto the span of $L$. The two new tables before
multiplication are the leading two-by-two part of $P$ and $hG-P$.
Indeed the $z$ directions are mutually orthogonal and the kernel is
constant over $L$. If $h=0$ the contribution is zero.

## Reproduction

Use `joint_harmonic.apply(s)` after `joint.extend`. The defaults use
levels one and two, the product of the two first levels and grouping
by degree towards $B$. The checker uses three levels, both degree
coordinates and mixed levels $(1,1),(2,1)$. It independently recomputes
the matching kernel by choosing a first edge, removing its endpoints
and dividing by the number of choices of distinguished edge in a
matching. Run `python3 -B -S control_harmonic.py` for direct comparisons
of 1,247, 19,024 and 43,964 matrix entries on H33 and its two labelled
refinements, including both symmetric triangles.

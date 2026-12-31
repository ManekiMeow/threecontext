# An explicit tolerance for the rigid-event counts

Write $\delta_i=1-9p_i$. In any positive three-context GHZ realization,
real or complex and in any dimension, call an event nearly rigid here
when $\delta_i\le1/2500$.

**Theorem.** Even one such event requires at least eleven events
in each other context. Three in one context require at least twelve
in each other context. In an opposite context of size eleven, two
such events have exactly one common neighbor, three private neighbors
each and four missed by both. This holds in every triangle-free
extension.

The first assertion and the degree bounds below are
[Theorem 3.2b](../../exclusions/128-discrepancy.md). The new step is
the two-list count and the threshold for three events facing eleven.
This gives a specific tolerance in the [compactness remark after
Theorem 3.1](../../exclusions/01-basic-bounds.md). At 31 events
Theorem 3.2b already applies to every event. Among the 32-event cases,
only the ten of $(10,11,11)$ could have any such events, now at most
two and with the stated lists on both sides.

## Proof

Fix an opposite context $B$ of size eleven. Every nearly rigid event
$i$ in $A$ has at least four neighbors and at least seven non-neighbors
in $B$ by Theorem 3.2b. Its list $L_i$ therefore has size four.

Use the unit state $\psi$ with $\langle g_i,\psi\rangle=\sqrt{p_i}$
for unit events. Write $P_C$ for the orthogonal projection onto the
third span and $f_b=\sqrt{p_b}g_b$. Set
$$
 r_i=(2P_C-I)g_i,\qquad
 w_i=\psi-2\sum_{b\in L_i} f_b .
$$
The $r_i$ are orthonormal. The $w_i$ are unit vectors.
Triangle freedom gives $\langle P_Cg_i,f_b\rangle=0$ on $L_i$,
and $\langle g_i,f_b\rangle=0$ off $L_i$. Hence
$\langle r_i,w_i\rangle=3\sqrt{p_i}$ by summing in $B$. In particular
$$
 \|r_i-w_i\|^2=2-2\sqrt{1-\delta_i}<\rho^2,\qquad
 \rho=201/10000 .
$$

Write $u_i=p(L_i)$, $m_{ij}=p(L_i\cap L_j)$ and
$M_{ij}=\langle w_i,w_j\rangle=1-2u_i-2u_j+4m_{ij}$.
For $i\ne j$ we have $|M_{ij}|<2\rho$ by replacing first one
vector and then the other by its reflection $r$. Since
$\langle r_i,\psi\rangle=\sqrt{p_i}$ and
$\langle w_i,\psi\rangle=1-2u_i$, we have
$$
 |u_i-1/3|<(\rho+1/7500)/2<.0102 .
$$
Thus $m_{ij}>1/12-.0102-\rho/2>0$. Also
$$
 u_i-m_{ij}=\tfrac14+\tfrac12(u_i-u_j)-\tfrac14 M_{ij}
 >.25-.0102-\rho/2>2/9 .
$$
At least three private events are needed by the probability cap.
There are only four neighbors, proving the pair claim.

Take three lists. Their pair intersections are either the same
singleton or three different singletons.

* For a common singleton, the union has ten events and misses one.
  Averaging the three formulas for its common mass gives the missed
  probability as $1/2-\sum_i u_i/3+\sum_{i<j} M_{ij}/6$.
  This exceeds $1/6-.0102-\rho>1/9$.
* Otherwise the union has nine events and misses two. Their combined
  mass is $1/4+\sum_{i<j} M_{ij}/4$. But
  $3+2\sum_{i<j} M_{ij}=\|\sum_i w_i\|^2>(\sqrt3-3\rho)^2$
  by orthonormality of the $r_i$. Thus the missed mass exceeds
  $1/4-3\sqrt3\,\rho/4>2/9$.

Both conclusions violate the cap. No hypothesis on the third size
or on maximality was used.

# Four additional bases through a vertex with at most three contacts

**Theorem (computer-assisted).** Suppose $G$ prescribes orthogonality
on four disjoint cliques of size $d$. Fix a vertex $x$ with at most
three allowed contacts in another cover. If no transversal through
$x$ avoiding prescribed edges hits four specified $d$-cliques in the
union, then any rank-$r$ representation in dimension $D$ satisfies
$$
 D/r\ge d+1/7.
$$
In particular in exact dimension $dr$ such a transversal always exists.

Let $s=D-dr$. Suppose $r>7s$. Take the notation of the
[three-row proof](../hit4/gap.md) with four specified rows instead.
Discard specified rows containing $x$ or all its allowed contacts in
$A$, since every transversal through $x$ automatically hits them.
Pad back to four slots with copies of $B$. Choose a unit vector
$u\in\operatorname{ran}P_x$ in the spans of $A,B,C$ and all four
slots. These seven restrictions cost at most $7s$ dimensions. In
particular at least one contact in $A$ is necessary.

Use the [four-slot test](README.md) with one modification. Pad the
list of allowed contacts in $A$ to four coordinates by **zero
projections assigned to all four slots**. This changes neither the
expansions nor the contact rules. Every omission label $I_l$ is
nonempty, and their union has size at most three.

Only the basic test **R** is now needed. Set $q_i=P_{a_i}u$ and use
the positive type sums $b_t,c_t$ of the contractions of $u$ in
$B,C$. The positive types use only allowed contacts with $x$ and
actual, unpadded $A$ vertices. Vertices missing $x$ or all these
vertices have zero contraction by expansion in $A$. All unused
types are assigned zero. In particular no positive type sees a
dummy coordinate. The forbidden products are zero by the graph
hypothesis. The three cover expansions and four slot expansions
of $u$ hold by construction, and all test variables remain inner
products of vectors of norm at most one. These are all the assumptions
of **R**. No rank-one condition, minimum transition support or upper
bound on the dimension is used.

There are 51 label orbits with union of size at most three. Each
uses an unrestricted **R** certificate in [the checker](check.py),
a subset of the existing 226 tests. Thus the original integer
certificates give a contradiction. This proves the theorem.

Run `python3 -I support3.py` in this directory to verify just these
51 cases with the [subset checker](support3.py).

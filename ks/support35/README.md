# Five additional bases at support three

**Theorem (computer-assisted).** Suppose $G$ prescribes orthogonality
on four disjoint cliques of size $d$. Fix a vertex $x$ with at most
three allowed contacts in another cover. If no transversal through
$x$ avoiding prescribed edges hits five specified $d$-cliques in the
union, then any rank-$r$ representation in dimension $D$ satisfies
$$
 D/r\ge d+1/8.
$$
In particular in dimension $dr$ such a transversal always exists.

Let $s=D-dr$. Suppose $r>8s$. Call the other covers $A,B,C$ with
at most three contacts allowed in $A$. Discard any specified row
containing $x$ or all its allowed contacts in $A$, since a transversal
through $x$ automatically hits it. Pad the list with copies of $B$.
Choose a unit vector $w\in\operatorname{ran}P_x$ in the spans of
$A,B,C$ and all five specified rows. These eight restrictions cost
at most $8s$ dimensions. At least one contact in $A$ is necessary.

Number the allowed contacts in $A$ as $a_1,a_2,a_3$, padding by zero
projections of empty membership if necessary. Let $q_i=P_{a_i}w$.
For each specified row $l$ let $I_l$ list the indices of $A$ contacts
missing from that row. All five labels $I_l$ are nonempty. The
[checker](check.py) enumerates the 103 patterns up to permutations
of the three coordinates and the five rows.

## The type test

In covers $B,C$ retain vertices with allowed contact to $x$ and to
at least one of the chosen $A$ vertices. All other projections kill
$w$ by orthogonality to $x$ or by expansion in $A$. Group each
retained vertex by its nonempty set $s_t$ of allowed $A$ contacts and
the set $m_t$ of specified rows containing it. We have
$s_t\subseteq I_l$ for all $l\in m_t$. Write $b_t,c_t$ for the
projections of $w$ onto these types in $B,C$, respectively.

A type $t$ in $B$ and a type $u$ in $C$ are orthogonal whenever their
memberships intersect. They must also be orthogonal if $s_t\cap s_u$
contains an index $i$ such that $i\notin I_l$ for every
$l\notin m_t\cup m_u$. Otherwise two contacting vertices, $a_i$
and $x$ give the desired transversal.

We have three orthogonal expansions
$$
 w=\sum_i q_i=\sum_t b_t=\sum_t c_t .
$$
Each specified row gives
$$
 \sum_{i\in I_l} q_i=\sum_{t:l\in m_t}(b_t+c_t).
$$
All remaining vertices in the cover of $x$ are perpendicular to $w$.

## Integer certificates

This is the [basic test R](../fourfour/README.md) with three
coordinates and five specified rows. Use real inner products and
average over the exchange $B,C$. Let
$$
 p_t=\|b_t\|^2,\quad z_i=\|q_i\|^2,\quad
 X_{tu}=\langle b_t,c_u\rangle,\quad Y_{ti}=\langle b_t,q_i\rangle .
$$
Thus $X$ is symmetric. Set its forced entries to zero and
$Y_{ti}=0$ for $i\notin s_t$. The checker takes inner products of
the displayed expansions with the type and coordinate vectors. With
$P=\operatorname{diag}(p)$ and $Z=\operatorname{diag}(z)$, the two
Gram matrices for $(b_t-c_t)/\sqrt2$ and for the sums $b_t+c_t$
together with the $q_i$ are
$$
 P-X\succeq0,\qquad
 \begin{pmatrix}2P+2X&2Y\\2Y^T&Z\end{pmatrix}\succeq0.
$$
All scalar variables have absolute value at most one. These are all
the assumptions of the 103 integer certificates. No dimension bound
or minimum support is used. Each certificate gives the contradiction
by the [integer residual check](../hit4/README.md#integer-verification).

Run `python3 -I check.py` in this directory. Verification uses only
the standard library. The optional generator `build.py` uses NumPy,
SciPy and SCS.

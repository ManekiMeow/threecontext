# Correlation between common-neighbor counts

Use [joint_correlation.apply(s)](joint_correlation.py) at $(10,10,11)$
with every degree at most four. The test allows singleton and
degree-two directions. There is one linear inequality per order of
the sizes and no new variables. It holds in any dimension for real
and complex events.

## The inequality

Fix a physical order $A,B,C$. For a pair $i,j$ write $m_X(i,j)$ for
the number of common neighbors in $X$, and $d_X(i)$ for the degree
towards $X$. Write $H_A$ for the number of unordered pairs in $A$
with $m_B=3$. For a pair in $B$ put
$$
w(b,b')=\max\{0,4+d_C(b)+d_C(b')-4m_C(b,b')\}.
$$
Set $g(h)=0$ for $h\le2$, $g(4)=4$ and $g(3)=2$, improving $g(3)$
to one when $A,B$ are the two tens. Then
$$
12H_A\le
\sum_{\{b,b'\}\subset B}\binom{m_A(b,b')}{2} w(b,b')
+3\sum_{i\in A,\, c\in C}g(m_B(i,c)).
$$
Pairs of $B$ with large overlaps in both directions earn little
on the right. For example $m_C=3$ gives zero weight, and $m_C=2$
gives just two if both degrees towards $C$ are three.

## Proof

Fix one pair contributing to $H_A$ with common triple $V$ in $B$.
For $c\in C$ let $z_c=|N_B(c)\cap V|$ and let $\tau$ count the
positions with $z_c=3$. Then
$$
2\sum_{\{b,b'\}\subset V}m_C(b,b')
=\sum_{c\in C}z_c(z_c-1)
\le \sum_{b\in V}d_C(b)+3\tau.
$$
The inequality is an equality except for a slack of one at each
$z_c=1$. Thus the three weights from $V$ sum to at least
$12-6\tau$. On summing over the pairs in $H_A$, the nonnegative
weight of $b,b'$ occurs at most $\binom{m_A(b,b')}{2}$ times.

Each contribution to $\tau$ is counted twice if we mark one endpoint
$i$ of the pair. Fix $i,c$ and write $h=m_B(i,c)$. For $h\le2$ no
contribution is possible. For $h=3$ the triple $V$ is fixed.
At most three events of $A$ can see all of $V$, since four such
events would give three identical lists towards $A$ in $B$.
Identical lists would allow a merger, giving a
[nine opposite a ten](../audit30/input/inputs.md) or
[three tens](../audit30/README.md), both excluded. Thus at most two
partners of $i$ contribute. When $A,B$ are both tens, the
[three-by-three exclusion](THREE_BY_THREE.md) leaves at most one.
For $h=4$ the four common $B$ vertices have at most twelve contacts
in $A$ besides $i$. Each contributing partner uses three distinct
contacts, giving at most four partners. This proves the claimed
bound on twice the sum of $\tau$.

## Averaging

Form the inequality first on labeled contexts, then average the
orders preserving the three sizes. The $A$ and $B$ terms use unordered
pairs and factors $\binom{|A|}{2}$ and $\binom{|B|}{2}$ respectively.
The $A,C$ term uses $|A||C|$ pairs. The three views used in the code
start with the orders $A,B,C$, $B,A,C$ and $A,C,B$. This counts both
physical tens correctly even when their roles are exchanged.

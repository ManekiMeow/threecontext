# The defect at one event tested against a second event

[Linear tests](joint_defect_pair.py) · [Direct checks](control_defect_pair.py)

Let $A,B,C$ denote the full context projections, $J$ the projection onto
the unit state, $S=2(A+B+C)-3I-3J$ and $E=I-J$. Write $g_i$ for phased
unit events and $f_i=\sqrt{p_i}g_i$. Use any triangle-free extension
in any dimension over either field. The [defect identity](JOINT_REVIEW_DEFECT.md)
gives $\|Sg_i\|^2=1-9p_i$ and $S\psi=0$. Hence for any ordered pair
of distinct events,
$$
100\left[(1-9p_i)(1-p_j)-|\langle g_j,Sg_i\rangle|^2\right]\ge0.
$$
This is 100 times the Gram determinant of $Sg_i,Eg_j$.
For two events in the same context with no shared neighbors it recovers
$9p_i+p_j\le1$. It also constrains pairs that share neighbors.

To read the determinant from the [pair moments](JOINT_SPECTRAL.md#pair-sums-and-local-pencils)
put $r=\sqrt{p_i p_j}$. On an edge between $A,B$ the entry is
$\langle g_j,g_i\rangle-3r$ because the events have no common
$C$ neighbor. On a nonedge between those contexts the entry is
$2\langle g_j,Cg_i\rangle-3r$. For distinct events within $A$
the entry is $2\langle g_j,(B+C)g_i\rangle-3r$.

In every case $9r^2$ cancels. Start with $100-90(10p_i)-10(10p_j)$.
On an edge add $-100|\langle g_j,g_i\rangle|^2+
60(10\operatorname{Re}\langle f_j,f_i\rangle)$.
Otherwise for $Q=C$ or $B+C$ as above add
$$
-400|\langle g_j,Qg_i\rangle|^2
+120(10\operatorname{Re}\langle f_j,Q f_i\rangle).
$$
For $B+C$ the square uses both individual squares and twice the real
product with conjugation. Average inside each profile without dividing
by its frequency. The implementation retains both orders and discards
identical rows.

Run `python3 -B -S control_defect_pair.py`. The real tests form the two
vectors directly from the labelled H33 data and the two split examples
and check each determinant and its profile average. The complex test
uses [the formal example](review_joint.py) for the identities only.

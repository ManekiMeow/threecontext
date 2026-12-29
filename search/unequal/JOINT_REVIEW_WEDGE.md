# Coupling the two ordered defect tests by exterior squares

[Optional rows](review_joint_wedge.py) · [Direct checks](review_joint_wedge_control.py)

This strengthens the [pair determinants](JOINT_DEFECT_PAIR.md)
by placing both orientations in one inequality. The new term tests
their consistency with the inner product of the two defects. The
argument uses arbitrary positive probabilities in any dimension,
over either field. All the entries for partners in the same context
are already [spectral moments](JOINT_SPECTRAL.md#pair-sums-and-local-pencils).

## A cancellation between two exterior products

Take two distinct events $i,j$ and put $E=I-J$, with $J$ projecting
onto the state, and $S=2(A+B+C)-3I-3J$. Write

$$
a=Eg_i,\quad b=Sg_i,\quad c=Eg_j,\quad d=Sg_j.
$$

Put $\beta=c^*a$, $s=c^*b=d^*a$ and $\tau=d^*b$.
The middle equality uses $ES=SE=S=S^*$.
Use the four bivectors

$$
P=a\wedge c,\quad R=a\wedge d,\quad
T=b\wedge c,\quad Q=b\wedge d .
$$

Write $m_{00},m_{01},m_{10},m_{11}$ for their respective squared norms.
Here $m_{10}$ and $m_{01}$ are the two [ordered slacks](JOINT_DEFECT_PAIR.md)
before scaling, and $m_{11}$ is the Cauchy slack for $Sg_i,Sg_j$.
For any $k>0$ take the real Gram of $(P,\sqrt{k}R)$ and
$(-kQ,\sqrt{k}T)$ in the direct sum of two exterior squares.
By the determinant identity
$(u\wedge v)^*(x\wedge y)=(u^*x)(v^*y)-(u^*y)(v^*x)$,

$$
 R^*T-P^*Q=(a^*b)(d^*c)-\overline\beta\tau
            -(a^*b)(c^*d)+|s|^2
          =|s|^2-\overline\beta\tau .
$$

The unrecorded product cancels since $d^*c=c^*d$ is real. Hence

$$
\begin{pmatrix}
 m_{00}+k m_{01} & k\Delta\\
 k\Delta & k m_{10}+k^2 m_{11}
\end{pmatrix}\succeq 0,\qquad
\Delta=|s|^2-\operatorname{Re}(\overline\beta\tau).
$$

The default scalar constraint tests this matrix on $(1,-1)$.
Before averaging its slack is exactly
$\|P+kQ\|^2+k\|R-T\|^2$. The choice $k=9$ is a small integer
test, with no optimality claim. One may use the full matrix instead.

## Reading the same-context entries

For $i,j\in A$ put $r=\sqrt{p_i p_j}$, $H=g_j^*(B+C)g_i$
and $L=g_j^*(BC+CB)g_i$. Then
$\beta=-r$, $s=2H-3r$ and $\tau=4L-9r$. The last identity follows
from the [same-context expansion](JOINT_SPECTRAL.md#pair-sums-and-local-pencils).
In particular

$$
\Delta=4|H|^2-12r\operatorname{Re}H+4r\operatorname{Re}L .
$$

Use the real part **after** complex multiplication in every squared
norm. With $w=100(4|H|^2-12r\operatorname{Re}H)$ and
$t_i=10p_i$, the scaled entries are

$$
\begin{aligned}
100m_{00}&=100-10(t_i+t_j),\\
100m_{01}&=100m_{00}-80t_j-w,\qquad
100m_{10}=100m_{00}-80t_i-w,\\
100m_{11}&=100-90(t_i+t_j)+81t_i t_j-100|\tau|^2,\\
100\Delta&=w+400r\operatorname{Re}L.
\end{aligned}
$$

The two projected cross terms in the marked Gram give
$10r\operatorname{Re}L$, while `path_norm` gives $|\tau|^2$.
Average within each ordered profile, including its indicator. The
scalar rows are deduplicated exactly. No new coordinates are required.

## Reproduction

Call `review_joint_wedge.apply(s)` after `joint_spectral.apply(s)`.
Pass `full=True` for the two-column form. Run
`python3 -B -S review_joint_wedge_control.py` to construct the four
bivector products independently from actual columns.
All 896 entries on the [formal complex example](review_joint.py)
agree as identities. On H33 and its two labelled refinements,
20, 252 and 656 entries agree respectively. The controls also check
positive semidefiniteness on each individual real pair and the 3, 21
and 50 scalar rows left after deduplication. No exclusion follows
from these controls.

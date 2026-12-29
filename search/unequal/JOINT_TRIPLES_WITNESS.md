# Counting witnesses of a missing edge

[This test](joint_triples_witness.py) assumes maximal triangle freedom.
It applies to all sizes, both fields and every dimension. It adds
no new variables. It uses a different missing edge from the one
in [the private-list thresholds](JOINT_TRIPLES_THRESHOLD.md).

Fix $x\in A$ with ordered degrees $d=(d_B(x),d_C(x))$ and choose
$i\in N_B(x)$ and $v\in C\setminus N_C(x)$ missing $i$. Put
$$
m=|N_A(i)\cap N_A(v)|.
$$
Maximality on $iv$ and containment in the second list give
$1\le m\le d_A(v)$. The event $x$ is excluded from that intersection.

Use ten times the real Gram $G$ of
$$
\psi,\ f_x,\ S_B(x),\ S_C(x),\ P_B f_x,\ f_i,\ f_v,\ P_i f_x.
$$
Here $S_X$ sums event vectors over a list, $P_B$ projects onto the
span of $B$ and $P_i$ onto the one event. The sums of $G$ with
weights $m-1$ and $d_A(v)-m$ are positive semidefinite. The same
weighted sums of $10-90p$ are nonnegative on each part of the
following partitions.

* In $A$ take $x$ and its complement.
* In $B$ take $i$, the rest of $N_B(x)$, and the complement of that list.
* In $C$ take $N_C(x)$, the event $v$, and the rest.

The required masses come from diagonal entries by orthogonality and
unit total mass.

## Computing the three sums

To sum $G$ or $d_A(v)G$ mark $x,v$ in order $(A,C,B)$. Then
$i$ ranges over the $B$ cell seen by $x$ only.

To sum $mG$ instead mark $x,y$ in order $(A,B,C)$ with $y\ne x$.
Take **all** choices
$$
i\in N_B(x)\cap N_B(y),\qquad v\in N_C(y)\setminus N_C(x).
$$
They form a Cartesian product. In particular $i$ and $v$ cannot
be adjacent because both see $y$. This counts each original triple
once for each of the $m$ choices of $y$.

When summing over $i$ replace $f_i$ by the cell sum and $P_i f_x$
by the projection onto that cell. Even their mutual product is
correct, since terms from different $i$ vanish. Multiply each entry
involving neither column by the number of choices of $i$. Likewise
when summing over $v$ use its cell sum for $f_v$ and multiply entries
omitting $f_v$ by the number of choices of $v$. The columns of the
other index are independent of this summation, so these steps can
be combined. For $x,v$ multiply the pair average by $ac$ and for
$x,y$ by $a(a-1)$, including the same degree indicator both times.
Reordering the physical contexts preserves averaging, also at equal
sizes.

Use `joint_triples_witness.apply(s)` after the base model.
Run `python3 -B -S control_triples_witness.py` for direct integer
checks on H33 and its two labelled splits. The [control](control_triples_witness.py)
computes the actual number of common witnesses for every marked triple.

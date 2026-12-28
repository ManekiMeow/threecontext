# Using the marked target as a third source

This [Gram test](joint_triples_anchor.py) extends the first
[matching kernel](JOINT_HARMONIC.md) to all three sources.
The target events themselves receive singleton labels. All entries use
existing pair coordinates in arbitrary dimension over either field.
No minimality, maximality or degree restrictions enter.

Fix a physical target $T$ of size $n$. For each event $i$, take
$U_i=N_T(i)$ when $i\notin T$, and $U_i=\{i\}$ when $i\in T$.
Define $h_i(v)=n[v\in U_i]-|U_i|$ for $v\in T$. Let $Y,Z$
be the two contexts other than the source of $i$, in increasing
physical label order. Take the four columns
$$
\Phi_i=(\psi,f_i,S_Y(i),S_Z(i)),\qquad
S_Y(i)=\sum_{k\in N_Y(i)} f_k.
$$
Group by source and by whether either degree reaches the cutoff
(default five). In each group $D$ form
$$
V_D(v)=\sum_{i\in D} h_i(v)\Phi_i.
$$
Use $10/n$ times the sum over $v$ of the real Gram on all the
$V_D(v)$, then average over the size-preserving physical orders.

The common coefficient for a pair of events $i,j$ is
$$
\frac1n\sum_{v\in T} h_i(v)h_j(v)
=n|U_i\cap U_j|-|U_i||U_j|.
$$
For two events outside $T$, use the common count towards $T$.
If just one is in $T$, the intersection size is the edge indicator.
If both are in $T$, the intersection size is the equality indicator.
The four columns are available as cell sums in every profile including
the other mark itself in an adjacent list. For distinct marks multiply
the pair average by the number of ordered pairs from the stated
sources. For a repeated mark of source size $a$, use $a$ times
the average over ordered pairs from that source, ignoring the partner.
The pair Gram scaling already supplies the factor ten.

## Three vector identities

For each $v$, summing the state column over all target groups gives
zero since $\sum_{i\in T}h_i(v)=0$. For each source $X\ne T$,
$$
\sum_{i\in T}h_i(v) S_X(i)
 = n\sum_{x\in N_X(v)}f_x - \sum_{x\in X}d_T(x)f_x
 = \sum_{x\in X}h_x(v)f_x.
$$
The implementation takes inner products against every column
and drops one dependent target column per identity before the PSD
test. With five as cutoff and two classes per source, this leaves at
most 21 columns per target size.

Use `joint_triples_anchor.apply(s)`. Set `limit=None` to distinguish
both degrees exactly. Run `python3 -B -S control_triples_anchor.py`
for direct labeled sums in both modes on H33 and its splits.
The [control](control_triples_anchor.py) checks 864, 6,576 and
8,544 entries, the three identities and PSD by integer arithmetic.
The [formal complex check](review_joint_anchor.py) compares 1,728
entries and the reduction identities in the threshold mode.

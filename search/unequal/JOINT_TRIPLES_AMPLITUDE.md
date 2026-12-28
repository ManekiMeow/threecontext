# List intersections with the transfer amplitudes at a common neighbor

This [test](joint_triples_amplitude.py) uses a triangle-free extension
in any dimension over either field. All variables already occur in
`unequal.build`. It applies to H33 and its splits as well as to $(10,10,11)$.
The centering uses the space available for the lists *after* fixing a
common neighbor. This is a restricted ground set for the
[first matching kernel](JOINT_HARMONIC.md).

## Vectors

In physical order $(A,B,C)$ of sizes $(a,b,c)$ write $g_i$ for phased
unit events, $f_i=\sqrt{p_i}g_i$ and $t_i=10p_i$. Fix $i\in B$ having
neighbors in $A$. Say its two degrees are $h=(d_A(i),k)$, with
$k=d_C(i)$. Take $l$ to be the minimum $k$ allowed by the $A,B$ edge
profiles. Put $L=c-l$. For $y\in N_A(i)$ denote the two degrees
$(d_B(y),d_C(y))$ by $d(y)$ and put $S_y=N_C(y)$.
Triangle freedom gives $S_y\subseteq C\setminus N_C(i)$.

Make an array of $L$ columns. The first $c-k$ positions are indexed by
$v\in C\setminus N_C(i)$. The final $k-l$ columns are zero.
At $v$, for each degree label $d$ take the two entries
$$
 \sum_{\substack{y\in N_A(i),\ d(y)=d\\ v\in S_y}}
   (\sqrt{t_i},u_{iy}),\qquad u_{iy}=\sqrt{10}\,g_i^*f_y .
$$
Also include one entry $\sqrt{t_i}\,1_{h=H}$ for each center degree
label $H$ with second degree greater than $l$.
Writing the columns as $V_r$, sum the real Gram
$$
 \sum_{r<s}\operatorname{Re}\big((V_r-V_s)(V_r-V_s)^*\big)
 = L\sum_r\operatorname{Re}(V_rV_r^*)
    -\operatorname{Re}\left((\sum_r V_r)(\sum_r V_r)^*\right)
 \succeq 0
$$
over $i$ and average over permitted physical orders.

## Reading the entries

For an ordered pair $y,z\in A$ with a common $B$ neighbor, its factor
in the centered list product is $L|S_y\cap S_z|-|S_y||S_z|$. Write
$J=N_B(y)\cap N_B(z)$, $F_J=\sum_{i\in J} f_i$ and $P_J$ for projection
onto those events. The two-by-two contribution before the factor is
$$
 10\operatorname{Re}
 \begin{pmatrix}
 \|F_J\|^2 & F_J^* f_z\\
 f_y^*F_J & f_y^*P_J f_z
 \end{pmatrix}.
$$
This follows by summing the products of $(\sqrt{t_i},u_{iy})$ and
$(\sqrt{t_i},u_{iz})$ over $J$. For $y\ne z$ use the common cell,
the two marks and their projections onto that cell.
Multiply by $a(a-1)$ for ordered samples.

For $y=z$ sum over edges $y,i$ first, multiplying the pair average
by $ab$. Use the centered factor $|S_y|(L-|S_y|)$ with the edge Gram
of $\sqrt{t_i},u_{iy}$, whose last diagonal is `energy`.
An edge also contributes to the column tagged by the degree of $i$
with factor $|S_y|(k-l)$ and the first column of that Gram.
Different center tags are disjoint. The diagonal for $h$ sums
$(k-l)(c-k)t_i$ at that degree, using $b$ times the root average in
order $(B,A,C)$. As in the other tests the compatible physical orders
are in bijection.

Call `joint_triples_amplitude.apply(s)` after `unequal.build`.
Run `python3 -B -S control_triples_amplitude.py` with assertions enabled.
This constructs the individual column differences on H33 and both splits,
checks their summed matrices with integers and compares every entry.

# Degree-three events missed by a four-cycle

For each $v\in C$ let $S_v$ count four-cycles between $A,B$ whose
four endpoints all miss $v$. The [four-cycle test](JOINT_TRIPLES.md)
computes $W=\sum_v D_v S_v$ for $D_v=10-90p_v=10-9t_v$. The
[degree-three cap](ROWCAPS.md) gives $64D_v\ge 1$ whenever $v$ has
degree three to either context. This yields a correction to $W\ge0$.
There are no restrictions on dimensions, field, context sizes or
other degrees, and no maximality or list distinctness assumption.

Let $m$ bound all degrees from $B$ to $A$. For $v\in C$ put
$$
U_v=\sum_{x\in A\setminus N_A(v)}
  \binom{|N_B(x)\setminus N_B(v)|}{2}
  \min(m-1,a-1-d_A(v)).
$$
Then $2S_v\le U_v$. Indeed, choose one of the two $A$-endpoints $x$,
then both $B$-endpoints $i,j$ from the indicated difference.
The remaining endpoint belongs to
$(N_A(i)\cap N_A(j))\setminus(N_A(v)\cup\{x\})$, with cardinality
bounded by the displayed minimum.

For $v$ with neither degree three, $10(1-64D_v)\le 9t_v$ by
$D_v\ge0$. Using $2S_v\le U_v$ on these events and the degree-three
cap on all others gives
$$
1280W-20\sum_v S_v
   +9\sum_{v:\,3\notin\{d_A(v),d_B(v)\}} t_v U_v\ge0.
$$
This uses only existing coordinates. For the middle term each
four-cycle with pairs $x,y$ and $i,j$ contributes
$c-|N_C(x)\cup N_C(y)|-|N_C(i)\cup N_C(j)|$ by triangle freedom.
Count by the two pairs in turn as for $W$. The last sum uses the
$v,x$ pair average multiplied by $ca$ in order $(C,A,B)$.
The catalog maximum from the reverse order $(B,A,C)$ suffices for
$m$. Exchange $A,B$ for the second bound when their sizes differ.

Use [joint_triples_missed.apply(s)](joint_triples_missed.py) to
add three scalar rows for $(10,10,11)$. Run
`python3 -B -S control_triples_missed.py` to check integer and rational
sums on H33, both splits and the formal [31-event control](review_joint.py).

# A two-percent exclusion for 31 events

**Theorem.** In any positive three-context GHZ realization of sizes
$10,10,11$, over the real or complex field and in any dimension,
$$
\max_i |s_i p_i-1|>1/50 ,
$$
where $s_i$ is the size of the context containing event $i$. This is
a relative deviation from the mean within that context. The case of
unrestricted probabilities remains open.

Assume otherwise. Work with the support or any triangle-free extension,
writing $A,B$ for the tens and $C$ for the eleven. A type $de$ in $A$
records degrees towards $B,C$ respectively, with analogous notation
in $B$. Write $n_{de}(A)$ for the number of such events.
By [the degree restrictions](TEN_FIVE.md), [sector bound](DOUBLE_CHARGE.md)
and [five-neighbor exclusion](FIVE.md), the types in either ten belong to
$$
33,34,35,43,44 ,
$$
and each degree out of $C$ lies in $\{2,3,4\}$.

## An exact count

Write $u=|E(A,B)|-30$, $v=|E(A,C)|-30$, $w=|E(B,C)|-30$.
Let $r_A$ count the degree-two directions from $C$ to $A$. For each
nonedge $bc$ between $B,C$, let $h$ count its common neighbors in $A$.
Set $S_A=S_A^0+S_A^+$, where $S_A^0$ counts nonedges with $h=0$ and
$S_A^+=\sum_{h\ge3}\binom{h-1}2$ sums over nonedges with $h\ge3$.

For each unordered pair in $A$, let $m,n$ count common neighbors in
$B,C$ respectively. Let $F_A$ count far pairs ($m=n=0$), $D_A$ double
pairs ($m,n\ge2$), and $N_A$ the sum of absolute values of the negative
terms in $\sum (m-1)(n-1)$. By [the local rules](DOUBLE_CHARGE.md),
each double pair has $m=n=2$. Hence
$$
\begin{aligned}
F_A+D_A-N_A&=\sum (m-1)(n-1)\\
&=1+w+n_{44}(A)+S_A-r_A. \tag{1}
\end{aligned}
$$

Indeed $\sum m=30+3u$ and $\sum n=24+3v+r_A$ by summing
$\binom d2=3d-6+\mathbf1_{d=2}$ over $B,C$ respectively.
Triangle freedom gives $\sum h=\sum_{i\in A}d_B(i)d_C(i)
=90+3(u+v)+n_{44}(A)$, and there are $80-w$ nonedges.
Thus $\sum mn=\sum\binom h2=\sum h-(80-w)+S_A$. Expanding over
the 45 pairs proves (1).

## Why equality is impossible

Let $I_A$ count events of types $34,35$ in no double pair.
The [double-pair bound](DOUBLE_CHARGE.md) gives
$$
D_A\le n_{34}(A)+n_{35}(A)-I_A+\tfrac{11}6 n_{44}(A)+\tfrac12 S_A^+.
$$
Since $v=n_{34}(A)+2n_{35}(A)+n_{44}(A)$, (1) yields
$$
1+w-v+I_A+n_{35}(A)+\tfrac16 n_{44}(A)+S_A^0+\tfrac12 S_A^++N_A
\le F_A+r_A\le1 . \tag{2}
$$
The last inequality combines [at most one far pair](FAR_FIFTY.md)
with [the degree-two exclusion](C_BLOCK.md). A degree-two event
towards $A$ excludes both a second one and any far pair there.

Add (2) to its counterpart with $A,B$ exchanged. The terms $w-v$
cancel. Every other term after the constant one on the left must
vanish on each side. Thus $v=w$, $F_A+r_A=1$, and
$$
I_A=n_{35}(A)=n_{44}(A)=S_A=N_A=0,\qquad D_A=v=n_{34}(A).
$$

If $F_A=1$, the [far-pair result](FAR_FIFTY.md) excludes a $34,43$
double pair because $S_A=0$. If $r_A=1$, both neighbors of this
degree-two event have type $33$. Indeed [each has type $33$ or $34$
and lies in no double pair](C_DEGREE.md), and $I_A=0$.
Now [the second marked pair test](C_BLOCK.md) again excludes a
$34,43$ double pair.

By [rules 1 and 2](DOUBLE_CHARGE.md), only $34,34$ double pairs remain,
and these are vertex-disjoint. Consequently
$D_A\le n_{34}(A)/2$, forcing $v=0$. But the eleven events have
at least $33-r_A\ge32$ edges to $A$, so $v\ge2$. This contradiction
proves the theorem.

## Verification

Run the following from this directory. The checks use integer or rational
arithmetic and only the Python standard library. The numerical solvers
used to discover certificates are unnecessary for verification.

```sh
set -e
for name in chain_bounds simplex five ten_five double_charge c_degree far_fifty c_block
do
    python3 -B -S "$name.py"
done
```

See also [the basic probability bounds](../audit30/input/inputs.md),
[the group inequality](PAIR_FIVE.md) and [the certificate method](MODEL.md).

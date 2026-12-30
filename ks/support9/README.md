# A three-coordinate transition in dimension nine

**Proposition (computer-assisted).** Four disjoint orthonormal bases in dimension nine whose union is KS have every transition support of size at least four.

Assume the contrary. The [two-coordinate argument](../six_dense.md) leaves minimum support three, and [the two-support bound](../double4.md) gives a lower bound of nine on the sum of any two support sizes at a ray.

Use the notation and short-chain reduction of [the support-three proof](../support3/README.md). In particular $w$ sees just $b_1,b_2,b_3$ in the second basis. The positive supports in the third and fourth bases are $C,D$. Write $q_i=P_{b_i}w$, $q_I=\sum_{i\in I}q_i$, $x(S)=\sum_{r\in S}P_rw$ and $p_r=\|P_rw\|^2$. A slot with label $I$ is an orthogonal pair $U\subseteq C,V\subseteq D$ with $x(U)+x(V)=q_I$ and $U\cup V$ orthogonal to the omitted $b_j$.

Every exchange in a chain uses at least four rays. For a pair label omitting $j$, the exchanged rays in the third and fourth bases all miss $b_j$. At most $18-9=9$ rays are available by the two-support bound at $b_j$. Thus there are at most two steps, and the same three slots as before suffice. The full label uses at most eighteen rays, hence at most four steps. The singleton argument is unchanged.

Apply the twenty tests of [the earlier checker](../support3/check.py) that omit the dimension-eight restriction. These are all cases except `3335551777`. The only case left has the three proper labels $\{1,2\},\{1,3\},\{1\}$, all nonempty as families. The full chain has exactly four steps.

### A shorter route to the support bound

Only a two-support sum of **seven** is needed above. It leaves at most
$18-7=11$ rays for a pair-label chain, still allowing only two steps.
Here is a way to obtain this without the two-support enumeration.

If there were two supports of size three at the same ray, take $|C|=3$
and $|D|\le9$. Every exchange of a pair label omitting $j$ uses at
most three available rays on the $C$ side and at most six on the $D$
side since the latter miss $b_j$. The whole chain therefore uses at
most nine rays and has at most two steps. The full label uses at most
twelve rays and thus at most three steps. The twenty unrestricted
certificates already exclude this case. Since minimum support is at
least three, the sum is at least seven. This leaves the rest of the
endpoint argument unchanged.

Once minimum support four is known, the [four-by-five
test](../four_five.md) covers both remaining pairs of sum below ten.
Indeed the [tensor padding argument](../double4.md) turns $(4,4)$ into
$(4,5)$ by splitting one positive ray on the second side. Every
contained basis lifts to all its copies, and a colouring through the
lifted root descends. Thus the dimension-nine deduction can omit both
the double-four and three-coordinate C++ enumerations.

## Orienting the full chain

Write $C_l,D_l$ for the sets entering and leaving in step $l$, with $1\le l\le4$. They partition $C,D$, respectively. We have $x(C_l)=x(D_l)\ne0$ and $C_i\perp D_j$ when $i<j$. Every pair in $C_1\times D_1$ hits the full chain.

After interchanging $C,D$ and reversing the chains if necessary, we can assume
$$
 |C_1|\le2,\qquad \text{every ray in }C_1\text{ sees every ray in }D_1.
$$
This follows at once from $x(C_1)=x(D_1)$ if $|C_1|=1$, and likewise after reversal if $|D_4|=1$. Otherwise both sizes are at least two. Every ray of $C_1$ has support at least three in the fourth basis and misses $D\setminus D_1$, so $|D_1|\ge |D|-6$. Likewise $|C_4|\ge |C|-6$. Counting the two middle exchanges gives
$$
 4\le |C_1|+|D_4|\le |C|+|D|-8-|D_1|-|C_4|\le4.
$$
Equality forces $|C_1|=2$ and $|D_1|=|D|-6$. The available neighbours in the fourth basis number exactly three. Each ray of $C_1$ therefore sees all of $D_1$.

## An endpoint restriction

Put $h=x(C_1)=x(D_1)$ and $M=\|h\|^2$. For any slot of a proper label $I$,
$$
 m_I=\langle h,q_I\rangle
 =\sum_{c\in U\cap C_1}p_c+\sum_{d\in V\cap D_1}p_d .
$$
At most one of the two intersections is nonempty. Thus $0\le m_I\le M$, with equality on the right exactly when the slot contains one entire side of this endpoint. In that case every pair in $C_1\times D_1$ hits the slot.

Write $t_i=\langle h,q_i\rangle$. These are real and nonnegative since $t_1=m_{\{1\}}$, $t_2=M-m_{\{1,3\}}$ and $t_3=M-m_{\{1,2\}}$. In fact $t_2,t_3>0$. If $t_2=0<t_3$, choose $c\in C_1,d\in D_1$ both seeing $b_3$, possible by the two expansions of $h$. They see one another and hit the full chain and every slot for $\{1,3\}$. This gives a colouring through $b_3$. The case $t_3=0<t_2$ is symmetric. If both vanish, all proper slots have mass $M$ and a pair seeing $b_1$ gives a colouring. Hence both pair-label masses are strictly between $m_{\{1\}}$ and $M$.

We claim that **no pair-label slot contains a ray of $C_1$**. Suppose a slot for $I=\{1,2\}$ contains $c\in C_1$. Then $U\cap C_1=\{c\}$ and $V\cap D_1=\varnothing$, so $m_I=p_c$. Since $C_1\perp D\setminus D_1$, the projection of $q_I$ onto $\operatorname{span} C_1$ is $P_cw$. Every slot for $I$ must contain $c$. Indeed a slot using the $C_1$ side has the same projection. A slot using the $D_1$ side would have $x(V\cap D_1)$ with this projection and squared norm $p_c$, hence equal to $P_cw$. This is impossible because the slot omits some member of $D_1$ and $c$ sees them all.

If $c$ sees $b_2$, choose $d\in D_1$ also seeing $b_2$ by $t_2>0$. The pair hits all slots required for index two, a contradiction. Thus $c$ misses $b_2$ and also misses $b_3$ by its slot membership. We obtain $P_c q_1=P_cw$. In the singleton slot only the terms from $C_1,D_1$ contribute to the projection on $c$. Their sum has squared norm $m_{\{1\}}$, implying $m_{\{1\}}\ge p_c=m_I$, again impossible. The other pair label is symmetric.

## One additional integer test

Use the membership types of [the support-three proof](../support3/README.md) with slot labels $3,3,3,5,5,5,1,7,7,7$ in bit notation. For $C$, membership in all three full slots means precisely membership in $C_1$. Discard these types if they have any pair-label memberships. This leaves 158 types on $C$ and 200 on $D$.

Use the real Gram matrix $G$ of the 358 class sums and the three $q_i$ directly, since the restriction is one-sided. Within each of the three parts all entries off the diagonal vanish. A class sum is orthogonal to $q_i$ outside its support. The same two tests as before force cross entries between $C,D$ to vanish if the types share a slot or would give a colouring. All remaining entries have absolute value at most one.

The equations $Av=b$ on the entries $v$ normalize $\sum_i\|q_i\|^2=1$ and take inner products of the cover sums and slot identities with the class sums and $q_i$. With integer data $y,F$ from [endpoint.json.gz](endpoint.json.gz), [check.py](check.py) computes $r$ in
$$
 r^Tv=y^TAv-\operatorname{tr}(F F^T G(v)).
$$
The values $y^Tb=-10^{16}$ and $\sum_j|r_j|=3\,773\,042\,183\,969$ contradict $-\sum_j|r_j|\le r^Tv\le y^Tb$. This proves the proposition.

Run `python check.py` in this directory for the additional test. The standard library suffices. The output gives the combined number of types, $y^Tb$ and $\sum_j|r_j|$. [build.py](build.py) is an optional numerical search using NumPy, SciPy and SCS. Run it with the checker in a separate directory to regenerate a certificate.

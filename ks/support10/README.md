# A three-coordinate transition in dimension ten

**Proposition (computer-assisted).** Four disjoint orthonormal bases in dimension ten whose union is KS have every transition support of size at least four.

Assume the contrary. Use the notation and short-chain reduction of [the support-three proof](../support3/README.md). The [two-coordinate argument](../six_dense.md) leaves minimum support three. A unit ray $w$ sees just $b_1,b_2,b_3$ in the second basis, with positive supports $C,D$ in the other two. Write $q_i=P_{b_i}w$, $q_I=\sum_{i\in I}q_i$, $x(S)=\sum_{r\in S}P_rw$ and $p_r=\|P_rw\|^2$. A slot with label $I$ consists of $U\subseteq C,V\subseteq D$ with $U\perp V$, $x(U)+x(V)=q_I$ and $U\cup V$ orthogonal to the omitted $b_j$.

In each nonempty family take a maximal chain, with $U$ increasing and $V$ decreasing. The full label is $\{1,2,3\}$ and all others are proper. Each exchange uses at least four rays. The singleton families have at most one member as before. All rays exchanged in a pair-label chain miss the remaining $b_j$, so [the two-support bound](../double4.md) leaves at most $20-9=11$ rays available. Consequently each pair label still needs at most three slots.

Write $C_l,D_l$ for the sets entering and leaving in step $l$ of the full chain, $1\le l\le n$. They partition $C,D$, respectively. We have $x(C_l)=x(D_l)\ne0$ and $C_i\perp D_j$ when $i<j$. There are at most five steps, hence at most four intermediate slots.

## How proper exchanges interact with the full chain

Suppose a step of a proper chain exchanges $X\subseteq C$ and $Y\subseteq D$, with $x(X)=x(Y)$. This exchange lies in a single position of the full chain.

Indeed let $E,F$ be the unions of the first $l$ groups in $C,D$, respectively. Taking the inner product of $x(X)=x(Y)$ with $x(E)=x(F)$ gives
$$
 \|x(X\cap E)\|^2=\|x(Y\cap F)\|^2.
$$
Since $E\perp D\setminus F$, the projection of $x(Y\cap F)$ onto $\operatorname{span}E$ is $x(X\cap E)$. Thus the two vectors agree. If the exchange straddled this cut, we could first exchange $X\cap E$ for $Y\cap F$, then the remaining portions. The new intermediate slot has the correct vector sum. Orthogonality follows from the original slots and $E\perp D\setminus F$. This contradicts maximality of the proper chain.

Now suppose this position is $l$. If $\min(|C_l|,|D_l|)\le3$, then $X=C_l$ and $Y=D_l$. Otherwise $X,Y$ and their complements in this position are all nonempty and give two smaller equalities. One of the four sets is a singleton. If the singleton is on the $C$ side, its ray lies in the span of its partner set on the $D$ side and therefore misses the other $D$ set. This allows its exchange first, refining the full chain. If the singleton is on the $D$ side, make its exchange last. Both contradict maximality.

If $X=C_l$ and $Y=D_l$, we may **delete an adjacent intermediate full slot**. In fact, a nonorthogonal pair $c,d$ sharing a neighbour $b_i$ and hitting all required proper slots cannot have just one member in position $l$. That member sees only indices of the proper label among the $b_j$, so the pair must hit both slots of its exchange. As the two hits cannot be simultaneous within either slot, both rays must then be in the exchange. Deleting the full slot between $l$ and $l+1$ could only newly admit $c\in C_{l+1},d\in D_l$. The analogous statement holds for deleting the preceding slot.

## Four full steps

For any list with at most three intermediate full slots, apply the twenty tests of [the earlier checker](../support3/check.py) other than `3335551777`. Those tests use just the slot conditions and absence of a triple hitting the retained list. They require no maximality. Lists with at most two intermediate slots are impossible. With three slots the only remaining proper labels are $\{1,2\},\{1,3\},\{1\}$, all present. We use $3,5,1$ for them in bit notation.

Suppose first $n=4$. If there is a proper step, its position must have at least four rays on each side, since deleting an adjacent slot gives a contradiction as above. The other three positions therefore have exactly four rays each, with $|C|=|D|=10$. At least one of the two end positions has this size. Orient the chain by interchanging $C,D$ and reversing the chains so that it comes first. The rays of $C_1$ miss $D\setminus D_1$ and have support at least three, so $|D_1|\ge3$ and $|C_1|=1$. Then $C_1$ sees all of $D_1$ by the equality of the group sums. The [dimension-nine endpoint argument and its certificate](../support9/README.md) apply verbatim after the orientation, a contradiction.

It remains to consider $n=4$ with **no proper step**. There is just one slot each for $3,5,1$. As in dimension nine, $|D_1|\ge |D|-7$ and $|C_4|\ge |C|-7$. The two middle positions use at least eight rays, so
$$
 |C_1|+|D_4|\le |C|+|D|-8-|D_1|-|C_4|\le6.
$$
Orient so $|C_1|\le |D_4|$. We need the following two tests with labels $3,5,1,7,7,7$.

* In `exclude_one`, no ray of $C_1$ is in the slot for $3$ without being in the slot for $5$.
* In `exactly_one`, every ray of $C_1$ is in exactly one of the two pair-label slots.

These suffice when $|C_1|\le2$. If the first test does not apply even after interchanging indices two and three, a ray exclusive to each of the two slots is present, exhausting $C_1$.

If $|C_1|=3$, equality holds in the displayed bound. Thus $|D_1|=|D|-7$, so each ray of $C_1$ sees every ray of $D_1$. Put $h=x(C_1)=x(D_1)$, $M=\|h\|^2$ and $m_I=\langle h,q_I\rangle$. As in [the endpoint argument](../support9/README.md), the two pair masses lie strictly between $m_{\{1\}}$ and $M$. Suppose the unique slot for $\{1,2\}$ contains a nonempty set $R$ of rays of $C_1$. It contains no rays of $D_1$ and $m_{\{1,2\}}=\sum_{c\in R}p_c$. None of $R$ sees $b_2$, since a ray of $D_1$ seeing $b_2$ exists and the pair would give a colouring. Also $R$ misses $b_3$ by the slot condition. Therefore the projection of $q_1$ onto $\operatorname{span}R$ is $x(R)$. Only the singleton slot terms in $C_1,D_1$ can contribute to this projection, implying $m_{\{1\}}\ge m_{\{1,2\}}$, a contradiction. This proves the restriction for `exclude_one`.

## Five full steps

If $n=5$, both supports are full and all positions have size four. We have $|C_1|=|D_5|=1$ by the same minimum support argument as above. If there is any proper exchange, delete one adjacent intermediate full slot. At least one end position is unchanged. The retained list still has no triple, so the same twenty earlier tests again force the three proper labels $3,5,1$. Orient to retain an unchanged first position and apply the dimension-nine endpoint argument and certificate.

If there is no proper exchange, take the twenty lists of proper labels from the earlier proof, keeping each label once. Append four full slots. For eighteen lists the tests here have no extra restriction. In the two lists with pair labels $3,5$ and either no singleton or only singleton $1$, the ray in $C_1$ and the ray in $D_5$ have **no proper memberships**.

To prove this for $C_1$, write $h,M,m_I$ as above. The numbers $t_2=\langle h,q_2\rangle=M-m_{\{1,3\}}$ and $t_3=\langle h,q_3\rangle=M-m_{\{1,2\}}$ are nonnegative, since each slot uses at most one side of the fully adjacent $C_1,D_1$. If $t_2=0<t_3$, the slot for $\{1,3\}$ contains one entire side and a pair seeing $b_3$ gives a colouring. The other case is symmetric. If both vanish, every proper slot has mass $M$ and a pair seeing $b_1$ gives a colouring. Thus both are positive. Each pair mass, and also the singleton mass when present, is strictly less than $M$. This excludes the only ray of $C_1$ from all proper slots. Reverse the chain for $D_5$.

## Exact checks

The two named tests use the separate $C,D$ type lists and real Gram matrix of [the dimension-nine check](../support9/README.md), with the indicated restriction only on $C_1$. The last three membership bits all set identify $C_1$. The other twenty tests use [the symmetric construction](../support3/README.md), with the two special restrictions imposed on both ends. In every case the checker verifies the integer certificate by testing $y^Tb+\sum_j |r_j|<0$ as in the earlier proofs. This completes the proof.

Run `python check.py` in this directory for the twenty-two additional tests. The standard library suffices. The output columns are case, number of types, $y^Tb$ and $\sum_j|r_j|$. [build.py](build.py) is an optional numerical search using NumPy, SciPy and SCS. Copy the two scripts into an empty directory to regenerate the certificates.

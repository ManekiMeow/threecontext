# A three-coordinate transition in dimension eleven

**Proposition (computer-assisted).** Four disjoint orthonormal bases in dimension eleven whose union is KS have every transition support of size at least four.

Assume the contrary. We use [the two-coordinate argument](../six_dense.md), [the support-three reduction](../support3/README.md) and [the dimension-ten exchange lemma](../support10/README.md). A unit ray $w$ sees just $b_1,b_2,b_3$ in the second basis. Write $C,D$ for the positive supports in the third and fourth bases, $f_r=P_rw$, $p_r=\|f_r\|^2$, $x(S)=\sum_{r\in S} f_r$, $q_i=f_{b_i}$ and $q_I=\sum_{i\in I}q_i$.

For each nonempty label $I\subseteq\{1,2,3\}$ take a maximal chain of slots $U\subseteq C,V\subseteq D$ as in the earlier proofs. Thus $U\perp V$, the selected rays miss the omitted $b_j$ and $x(U)+x(V)=q_I$. Use bits $1,2,4$ for the indices. The full label is $7$. When writing sets as subscripts, we abbreviate $\{1,2\}$ to $12$ and similarly for $13$.

Each exchange uses at least four rays. The singleton families have at most one slot. Each pair-label chain has at most three steps, since [the two-support bound](../double4.md) at the omitted $b_j$ leaves at most $22-9=13$ rays available. The full chain has $n\le5$ positions $C_l,D_l$, exchanging $D_l$ for $C_l$ at step $l$. Thus $x(C_l)=x(D_l)$, and $C_i\perp D_j$ if $i<j$. There are $n-1$ intermediate full slots.

## Reductions used throughout

Each proper exchange lies in one full position, by [the exchange lemma](../support10/README.md). If it occupies only part of that position, both sides of the position have size at least four. If it occupies the entire position, any nonorthogonal pair sharing an index and hitting the required proper slots cannot have just one ray in this position. Consequently we can merge this position with a neighbour by deleting the intervening full slot. If two distinct positions are occupied in full, we can delete two slots. Indeed partition the ordered positions into consecutive intervals with at most one unoccupied position in each. Retain the cuts between intervals. Any nonorthogonal pair hitting those cuts lies in one interval. If its positions differ, at least one is occupied in full, which violates the proper-slot requirement.

Whenever at most two intermediate full slots remain, we obtain a contradiction. For the patterns containing pair labels, the sixteen tests here with **four** slots per pair and two full slots suffice, using repetition as needed. The patterns without pair labels are already covered by [the earlier checker](../support3/check.py). We may therefore assume at least three intermediate slots remain. When there are just three and each pair label has at most three slots, the earlier tests excluding `3335551777` force exactly the three proper labels $3,5,1$.

For any $X\subseteq C,Y\subseteq D$ with $h=x(X)=x(Y)\ne0$, put $M=\|h\|^2$, $t_i=\langle h,q_i\rangle$. For each present label and any of its slots,
$$
 0\le m_I=\langle h,q_I\rangle
 =\sum_{r\in U\cap X}p_r+\sum_{r\in V\cap Y}p_r\le M .
$$
This is the squared projection of $h$ onto an orthogonal set. When $|X|=|Y|=2$, the bipartite graph of nonzero overlaps has at most one missing edge. Each vertex has a neighbour, and a matching alone would give shared rays by the equality of sums. A slot of mass $M$ then contains one entire side. Indeed a mixed choice of one ray from each side expanding $h$ would again give a shared ray.

Write $a=|C_1|$, $b=|D_n|$. Minimum support three gives
$$
 |D_1|\ge |D|-8,\qquad |C_n|\ge|C|-8 .
$$
Equality in either bound makes every ray on one side of that end position see every ray on the other. We call such a position complete. A position with a singleton side is also complete. These observations imply
$$
 a+b\le16-\sum_{1<l<n}(|C_l|+|D_l|).
$$
We can interchange $C,D$ and reverse all chains.

### Complete end positions

Suppose the proper labels are $3,5$ with or without singleton $1$. At a complete end position, every slot of mass $M$ contains an entire side. The [endpoint argument](../support9/README.md) gives $t_2=M-m_{13}>0$ and $t_3=M-m_{12}>0$. Indeed if $t_2=0<t_3$, choose two rays on opposite sides seeing $b_3$. They hit all required slots. The other case is symmetric, and if both vanish, index one works. This argument also applies without the singleton label.

Suppose further that no proper exchange occurs at this position. The local memberships in each proper chain are then fixed. Every member of a pair-label slot here sees only $b_1$ among the three indices. For example, a member of a $12$ slot seeing $b_2$ could be paired with an opposite ray seeing $b_2$ since $t_2>0$. This would give a colouring. A singleton side cannot have any proper memberships, since all proper masses are strictly less than $M$.

With singleton label $1$ present, orient the complete end first. **No ray of $C_1$ can have a pair-label membership.** Otherwise the rays $R$ of $C_1$ in a $12$ slot see only $b_1$ and the slot misses $D_1$. Thus $m_{12}=\sum_{r\in R}p_r$. The projection of $q_1$ onto $\operatorname{span} R$ is $x(R)$. Only the terms of the singleton slot in $C_1,D_1$ contribute to that projection. This contradicts $m_1<m_{12}$. The case of $13$ is identical. With three intermediate full slots this is the restriction proved impossible by [the dimension-nine certificate](../support9/check.py).

## Four full positions

If a proper exchange occupied a whole position we could delete a slot. Thus all proper exchanges, if any, occur within one position of size $p\ge8$, since two such positions and two further exchanges would use at least 24 rays. This position uses at most ten rays, so no pair-label chain has more than two steps. The proper labels must be $3,5,1$.

If there is no proper exchange, these labels have one slot each. The two tests from [dimension ten](../support10/README.md) give $|C_1|\ge3$, and likewise $|D_4|\ge3$ by reversal. The additional tests `exclude_2`, `exclusive_2`, `exclude_3`, `exclusive_3` give $|C_2|,|C_3|\ge3$. At position $i$, the first test rules out absence of a $C_i$ ray belonging to $12$ but not $13$. Interchanging two and three forces a ray of the opposite kind as well. If these exhaust $C_i$, the second test rules out the case where every member lies in exactly one pair slot. By reversal both $D_2,D_3$ have size at least three too. The middle positions now use at least twelve rays and $a+b\le4$, a contradiction.

If a proper exchange occurs at a middle position, the two middle positions again use at least twelve rays, so $a+b\le4$. At least one end is complete, since either it has a singleton side or $a=b=2$ and both end bounds are equalities. This is impossible by the complete-end argument above.

### A proper exchange at an end

Orient this position last. The first end cannot be complete, so $a\ge2$ and $|D_1|\ge |D|-7$. Counting both middle positions gives
$$
 |C|+|D|\ge 2+(|D|-7)+8+p,
$$
so $p=8$, $|C|=11$ and $|C_4|=|D_4|=4$. Each $d\in D_4$ sees at least three rays of $C_4$ because $C$ is the entire third basis.

Take a proper exchange $X,Y$ within this position, say for $12$. Each set and each complement in its side of the position has size at least two, since a singleton would refine the full chain as in the exchange lemma. Hence all four sizes equal two. Set $h=x(X)=x(Y)$. We have $t_3=0$, $m_1=m_{13}=t_1$ and $t_2=M-t_1$. Every nonorthogonal pair in $X\times Y$ hits all full slots and the whole $12$ chain.

If $t_2=0$, every singleton and $13$ slot contains an entire side of this exchange. The singleton slot provides a side seeing $b_1$, and the opposite side has some ray seeing it too since $t_1=M$. Pair it with a neighbour to obtain a colouring. If $t_2>0$, there are rays seeing $b_2$ on both sides. They cannot see each other. Thus they form the unique missing edge. The two other rays, say $x'\in X,y'\in Y$, see only $b_1$ among the three indices. If $t_1>0$, each singleton and $13$ slot contains $x'$ or $y'$, giving a colouring. We conclude that $t_1=0$.

Write $R=C_4\setminus X$ and $S=D_4\setminus Y$. Every ray of $Y$ sees both rays of $R$, and every ray of $S$ sees both rays of $X$. Indeed it sees at least one of the two, and the two projections sum to zero by $x(R)=x(S)$ and $x(X)=x(Y)$. Consequently the slot immediately after the proper exchange contains exactly $X$ within $C_4$ and nothing in $D_4$. The preceding slot contains $Y$, excluding any persistent member of $R$, and the new slot excludes all of $S$. For every $d\in S$ this gives
$$
 P_d q_{12}=P_d x(X)=0,\qquad P_d q_3=f_d .
$$

Take the singleton slot and any $13$ slot. Both miss $X,Y$ since $t_1=0$. In each slot only members of $R$ can contribute to the projection on $y'$, and that projection is $f_{y'}$. The projections of the two members of $R$ sum to zero. Thus both slots use exactly the same one member of $R$. Subtract their projections onto each $d\in S$. Since $q_{13}-q_1=q_3$, the difference is $f_d$, forcing every $d\in S$ into the $13$ slot. But the selected member of $R$ cannot miss all of $S$, as $x(R)=x(S)$. This is a contradiction.

## Five full positions

Here $a+b\le4$, so there is a complete end. Each position has size at most six. Any proper exchange therefore occupies its full position. If exchanges occur at two positions, deleting two full slots suffices. If they occur at just one, each pair label has at most two slots. Delete an adjacent cut to deduce that the proper labels are $3,5,1$.

That occupied position cannot itself be a complete end. Indeed if it exchanges for $12$, then $t_3=0$. If $t_2>0$, two opposite rays seeing $b_2$ give a colouring. Otherwise $m_1=m_{13}=M$ and index one works. The case $13$ is symmetric. Thus we can choose the cut to delete so that a complete end is unchanged, and apply the dimension-nine certificate as above.

It remains to consider **no proper exchange**. We use the eighteen unrestricted four-slot tests of [dimension ten](../support10/check.py). Only the patterns $3,5$ and $3,5,1$ remain. If both ends are complete, pair-slot members in $C_1,D_5$ see only $b_1$. Tests `357777` and `3517777` impose this restriction. Otherwise orient the incomplete end last. We have $b\ge2$, $|C_5|\ge|C|-7$, hence $a=1$, $b=2$, all three middle positions use four rays each and $|D_1|=3$. The last equality follows from $|D_1|=|D|-8\le3$ and the size of the first exchange. The sole ray of $C_1$ has no proper memberships. Test `single` rules out the pattern $3,5$ with this restriction.

### The second position in the remaining pattern

We have labels $3,5,1$, with $C_1$ free of proper memberships and all pair-slot members of $D_1$ seeing only $b_1$. Test `pure` rules out the case where every member of the $12$ slot in $C_2,D_2$ sees only $b_1$. Therefore some such member sees $b_2$. Likewise the $13$ slot here has a member seeing $b_3$.

Use $h=x(C_2)=x(D_2)$. The position must have sizes two and two. Indeed a singleton side makes it complete, contradicting the preceding two memberships by the same complete-position argument, which for this claim needs only that every pair in the position hits the full chain. We cannot have both $t_2,t_3>0$. Otherwise a member seeing $b_2$ in $12$ must miss an opposite ray seeing $b_2$, and the analogous fact holds for $13$. Both would require the unique missing edge, whose two endpoints would then see both $b_2$ and $b_3$, impossible for a member of either slot.

Interchange indices two and three to take $t_2=0$. Then $m_{13}=M$, so the $13$ slot contains one entire side. Test `side` rules out the $C_2$ side. Thus the whole of $D_2$ lies in $13$. Let $c\in C_2$ be a $12$ member seeing $b_2$. Since $t_2=0$, the other ray of $C_2$ sees $b_2$ as well. A ray $d\in D_2$ seeing $b_3$ exists. The other side must also see $b_3$, since $t_3>0$ (if $t_3=0$, the singleton slot has mass $M$ and neither side can lie in it). The resulting missing edge is between $d$ and the ray other than $c$. Thus $c$ sees both rays of $D_2$ and only the other ray $d'$ of $D_2$ can be in the singleton slot at this position. The singleton mass here is $t_1=m_{12}>0$, forcing $d'$ into it. If $c$ saw $b_1$, then $c,d'$ would give a colouring. Hence $c$ sees only $b_2$ among the three indices.

Finally project the singleton and $13$ slots onto $c$. Both projections vanish. The contributions from $D_2$ are $P_c f_{d'}$ and $f_c$, respectively. Both are nonzero and they differ since $c$ sees $d$. They must be cancelled by contributions from $D_1$, since $c$ misses the later $D$ positions. At most one ray of $D_1$ can contribute. In fact one of the three rays is in $12$ by $m_{12}>0$ at the first position and therefore misses $c$. A different ray sees $b_2$ by $t_2>0$ at that first position and has no proper memberships. Two different nonzero contributions from a single ray are impossible.

## Exact checks

Run `python check.py` in this directory for the twenty-five additional tests. The standard library suffices. The digit strings use the symmetric Gram construction of [the support-three proof](../support3/README.md). The named cases use the separate type lists and real Gram matrix of [the dimension-nine proof](../support9/README.md). For $k$ intermediate full slots, a ray with $j$ full memberships is at position $k+1-j$ on $C$ and $j+1$ on $D$. This implements the restrictions in the proof. Each integer test checks $y^Tb+\sum_j|r_j|<0$. The output gives case, number of types, $y^Tb$ and $\sum_j|r_j|$. [build.py](build.py) is an optional numerical search using NumPy, SciPy and SCS. Copy the two scripts into an empty directory to regenerate certificates.

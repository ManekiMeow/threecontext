# Nested mixed bases with two positive parts

**Proposition.** Let $w$ be a ray of a cover $D$ of four disjoint bases,
seeing $k\le5$ rays $A$ in a second cover. Write $B,C$ for the rays it
sees in the other two covers. Suppose the bases still to be hit by
a transversal through $w$ have their positive parts in $B\cup C$, with
the $B$ parts ordered by inclusion. Then a colouring through $w$ exists.
There is no bound on dimension, either of the other supports or the
length of the chain.

One may first discard bases automatically hit by all transversals, for
example by Proposition 5.27. The nested positive parts used below must
come from actual contained bases. This matters when taking joins in a
lattice of formal expansions.

## A bound on the spans of successive exchanges

Adjoin the complete covers corresponding to $C$ and $B$ as endpoints,
starting with positive part $C$ and ending with $B$. Delete duplicate
positive parts. Write the resulting bases as $T_0,\ldots,T_n$. Inclusion
of $B$ pieces implies reverse inclusion of $C$ pieces, since a positive
$C$ ray is included precisely when it misses the selected $B$ rays.
Thus there are partitions into nonempty groups $B_l,C_l$ such that
$$
 T_j^+=\bigcup_{l\le j} B_l\ \cup\ \bigcup_{l>j} C_l .
$$
Writing $f_x=P_xw$, subtract successive expansions of $w$ to obtain
$h_l=\sum_{B_l} f_x=\sum_{C_l} f_x$. Write $G_l=\operatorname{span}(B_l\cup C_l)$
and $Q_l=G_l\ominus\operatorname{span} B_l$. For a subspace or an
orthogonal set $S$, write $P_S$ for its orthogonal projection.

For $q\in\operatorname{span} A$ one has
$$
 \boxed{\displaystyle
 \sum_l\|P_{G_l}q\|^2\le2\|q\|^2-|\langle w,q\rangle|^2.}
$$
In fact, $Q_l$ is orthogonal to the positive rays of $T_l$. The earlier
$B$ groups are orthogonal to $C_l$ and the later $C$ groups to $B_l$
by the displayed bases. Further, any zero-weight filler of $T_l$ already
present at an earlier step misses $C_l$ as well as $B_l$.
Thus $Q_l$ is spanned within the fillers first occurring at step $l$.
These lists are disjoint, and omit the zero-weight rays of the $C$
cover since those occur at step zero. Their total squared weight on
$q$ is at most that of the zero-weight rays of the $B,D$ covers,
namely $\|q\|^2-\|P_Bq\|^2+\|q\|^2-|\langle w,q\rangle|^2$.
Adding back the contributions of $B_l$ proves the bound.

## An opposite inequality in the absence of a triple

Write $q_i=P_{a_i}w$ for $a_i\in A$. An edge between $B_l,C_l$ with
a common neighbour $a_i$ already hits the entire chain. Assume no
such edge exists. Let $S_{li}$ consist of the rays of $B_l\cup C_l$
seeing $a_i$. They form an orthogonal set. Put $y=P_{S_{li}}h_l$
and $t=\langle q_i,h_l\rangle$. Since each of $B_l,C_l$ separately
expands $h_l$, one has
$$
 \langle q_i,y\rangle=2t,\qquad
 \langle q_i,h_l-y\rangle=-t.
$$
The two vectors are orthogonal and belong to $G_l$. Consequently
$$
 3|t|\le\|P_{G_l}q_i\|\,\|h_l\|,
$$
by taking the inner product with $2y-h_l$, of norm $\|h_l\|$.
Since $\sum_i q_i=w$ and $\langle w,h_l\rangle=\|h_l\|^2$,
$$
 \frac9k\le\sum_{l,i}\|P_{G_l}q_i\|^2
 \le 2-\sum_i\|q_i\|^4\le 2-\frac1k .
$$
Here $\sum_l\|h_l\|^2=1$. This excludes $k<5$.
For $k=5$ equality forces $t=\|h_l\|^2/5$ for every $i,l$, and
$P_{G_l}q_i=3(2y-h_l)/5$. For any $b\in B_l$ seeing $a_i$ it follows
that $P_bq_i=3f_b/5$, while all other $P_b q_i$ vanish. Summation over
$i$ would require $b$ to see exactly $5/3$ members of $A$, impossible.

# The two dimension-free spectral inputs

Here is a derivation of B8. It uses no estimate from the large certificates. We may restrict to the span of the events and then pad with unused dimensions to make its dimension $19+q$, $q\ge0$. This also covers a realization in an infinite-dimensional space.

Take $F=A+B+C$ for the three rank-ten context projections. Write
$$
Q=\sum_{X\ne Y}\operatorname{tr}(XY)
 =\sum_{X\ne Y}\sum_{i\in X,j\in Y}|g_i^*g_j|^2 .
$$
Only cross-context ordered pairs count. Since $\operatorname{tr}(ABC)=0$ by triangle freedom, the first three power traces of $F$ are $30,30+Q,30+3Q$. Remove the state with eigenvalue three and put $S=2F-3I$ on its orthogonal complement. There the three projections have rank nine. Direct expansion gives
$$
-3I\le S\le3I,\quad \operatorname{tr}S=-3q,\quad
\operatorname{tr}S^2=4Q-78+9q,\quad
\sum_s s^2(3+s)=6. \tag{1}
$$
In the last formula $s$ ranges over the eigenvalues of $S$. All costs are nonnegative.

## Comparing the two signs

Mark the $q$ lowest positions and write $m=3+s$ on each marked position. Let $e=\sum m$ and $P=\sum m(3-m)^2$ over those positions. The top eighteen sum to $-e$. List their negative magnitudes $u_i$ and positive entries $v_i$ separately, decreasing and padded by zeros. We need
$$
\sum_{i\le k}u_i\le e+\sum_{i\le 3k}v_i,\qquad
\sum_{i\le k}v_i\le\sum_{i\le 3k}u_i. \tag{2}
$$

First take three rank-nine projections on eighteen dimensions, without any triangle assumption. For a generic triple of ranges $L,M,N$, the first two are complementary and $N$ is the graph of an isomorphism $T:L\to M$. Given $k$ bottom negative eigenvectors of twice the sum minus three, write them as $x_j+Ty_j$ with $x_j,y_j\in L$. Let $H$ span all $x_j,y_j$. Then $W=H\oplus TH$ has dimension at most $4k$ and contains the eigenvectors. Each range meets $W$ in at least $\dim H$ dimensions, so the compressed trace of twice the sum minus three is at least $6\dim H-3\dim W=0$. The trace remaining after the $k$ vectors is bounded above by the sum of the $3k$ largest positive parts, by the variational trace bound. This proves the first inequality with $e=0$. If there are fewer negative entries, use just their count. Taking complementary projections proves the reverse. General position is dense by perturbing the three bases to make each pairwise concatenation nonsingular. Continuity removes this restriction.

Now compress the original three projections to the top eighteen. Each compression is a positive contraction of rank at most nine. Increase it to a rank-nine projection by projecting onto a nine-space containing its range. Each sorted eigenvalue of twice the sum minus three increases weakly, and the total increase is $e$, since the new trace is zero. At each position the drop in negative magnitude **plus** the rise in positive part equals its increase, even crossing zero. Hence the loss when transferring the first partial-sum inequality back is at most $e$ in total. The reverse inequality only improves. This proves (2).

## Extremal entries

Put $u=u_1$, $v=v_1$, using zero for an absent sign. Every marked entry is at most $-u$ if $u>0$, so $P\ge u^2 e$. If no negative entry occurs on top then all eighteen entries are zero. Always $0\le m\le3$. The top three positive parts cost at least
$$
f((u-e)_+),\qquad f(t)=t^2+t^3/9,
$$
by (2) and convexity of $t^2(3+t)$.

* For $2\le u\le3$, (1) costs at least $u^2(3-u)+u^2e+(u-e)_+^2\ge u^2(4-u)\ge8$. The first inequality uses $u^2\ge2u$, the second follows by checking the endpoints and the interior maximum.
* For $3/2<u<2$, the negative entry alone costs more than $27/8$. If $1\le e\le3/2$, then $P\ge e(3-e)^2\ge27/8$. For $e\ge3/2$, use $P\ge u^2 e\ge27/8$. If $0\le e\le1$, use $P\ge4e$ and the tangent $f(3/2-e)\ge21/8-(15/4)e$. The total is again strictly above six.

This proves $u\le3/2$. Suppose $v\ge11/10$. If $u\ge1$, its cost is at least two, which together with $v^2(3+v)$ exceeds six. Otherwise $t^2(3-t)$ is convex increasing on $[0,1]$. By (2) and Jensen the first three negative entries and $v$ cost at least $4v^2+8v^3/9>6$. Thus $v<11/10$ and **$F\le41I/20$ off the state**.

## Total squared overlap

Write $U_j=\sum u_i^j$, $V_j=\sum v_i^j$ and $w=U_2+V_2$. Group consecutive triples of $v$ into sums $b_i$. Multiply (2)'s first partial-sum inequalities by successive differences of the decreasing weights $j u_i^{j-1}$ and sum. Convexity at $u_i$ gives $u_i^j-b_i^j\le j u_i^{j-1}(u_i-b_i)$, so for $j=2,3$,
$$
U_j\le\sum b_i^j+j(3/2)^{j-1}e\le3^{j-1}V_j+j(3/2)^{j-1}e.
$$
It follows that
$$
U_3-V_3\le8U_3/9+3e/4\le4U_2/3+3e/4\le w+7e/4 .
$$
Since $6=3w+V_3-U_3+P$, this gives $w\le3+7e/8$. Finally
$$
4Q-78=w-\sum m(6-m)\le w-3e\le3 .
$$
This proves **$Q\le81/4$**. In the model the variable for this sum stores $Q/32$. The retained row has constant 81 and coefficient $-128$ on that variable. This calculation does not use any of the excluded global rows.

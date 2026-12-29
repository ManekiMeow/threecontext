# Common neighbors of a set in a ten

In every positive three-context GHZ realization with a ten-event context $A$, choose $k$ events there. In either other context $B$ the following numbers of events must miss at least one of the chosen events.

| $k$ | 2 | 3 | 4 | 5 | 6 | 7 or more |
|---|---:|---:|---:|---:|---:|---:|
| At least this many outside the common list | 5 | 6 | 7 | 8 | 8 | 9 |

Both other sizes are unrestricted. This holds in every dimension over either field and in every triangle-free extension.

**Between two tens**, in particular, there are no complete bipartite subgraphs $K_{2,6},K_{3,5},K_{4,4}$. Towards an eleven the first four forbidden sizes are $2\times7,3\times6,4\times5,5\times4$ with the rows in the ten.

## Three or more rows

Use the weighted vectors $f_i$ of state product and squared norm $p_i$ in [the model](MODEL.md). Let $H$ be the sum of the $k$ selected vectors in $A$, and $K$ the sum of all their common neighbors in $B$. Write $p=\|H\|^2,q=\|K\|^2$. If $t$ members of $B$ lie outside the common list, then
$$
p\ge(k-1)/9,\qquad q\ge(9-t)/9
$$
by $p_i\le1/9$. It suffices to treat $k=3,4,5,7$ with $t\le\min(k+2,8)$. Both masses are strictly between zero and one, since a whole target list would contradict triangle freedom and the state sums in the third context.

Write $P_A,P_B,P_C$ for the projections on the state complement, and $E=P_A+P_B+P_C-3I/2$ there, extended by zero on the state. If $g_i$ is a normalized event, $4\|Eg_i\|^2=1-9p_i$ by [the reflection identity](../../exclusions/95-cubic-analytic.md). Set
$$
a=\frac{H-p\psi}{\sqrt{p(1-p)}},\qquad
b=\frac{K-q\psi}{\sqrt{q(1-q)}},\qquad
r=\sqrt{\frac{pq}{(1-p)(1-q)}}.
$$
The full projections of $H,K$ into $C$ are orthogonal since the two lists cannot touch a common event of $C$. Thus $(a,P_C b)=-r$, taking real products. Use
$$
2P_A P_C P_B=P_A E P_B+P_A(P_C-I/2)P_B .
$$
The second term has operator norm at most $1/2$. Consequently $4r\le1+2\|Ea\|$. The squared Frobenius norm of $E P_A$ is $1/4$ by summing the reflection identity in the ten. This gives $r\le1/2$.

We can also bound $Ea$ using only the other $10-k$ events, since $E\psi=0$. Cauchy gives
$$
4\|Ea\|^2
\le\frac{(1-p)\sum_{i\text{ outside}}(1-9p_i)}{p(1-p)}
=9-\frac{k-1}{p}.
$$
For each of the four $k$ values the initial mass bounds give
$$
r^2\ge\frac{(k-1)(9-t)}{(10-k)t}>(19/40)^2 .
$$
Hence $2\|Ea\|>9/10$, giving $p>(k-1)/8.19$. Replacing $10-k$ in the denominator of the last bound by $8.19-(k-1)$ now gives $r^2>1/4$ in all four cases, a contradiction. Monotonicity in the number selected gives the other entries of the table.

## Two rows using eleven vectors

Suppose $x,y$ in the ten have at most four exceptions to their common list in $B$. Set $H=f_x+f_y$, and let $K$ sum the common $B$ neighbors as above. Write $\Pi_A,\Pi_B,\Pi_C$ for the full projections.

On each of the two opposite sides, split the neighbors into those private to $x$, private to $y$, and common. Define

* $b$ as the projection of $H$ to the private spans in $B$ combined,
* $c$ as its projection to the private spans in $C$ combined,
* $d$ as its projection to the common span in $C$,
* $V=\Pi_A K,\ Z=\Pi_C K$.

Use the real Gram matrix $G$ of $\psi,H,K,b,c,d,V,Z$ in that order. Write $b_-,c_-$ for the same private projections with the $y$ part subtracted instead of added. Let $J$ be the real Gram of $f_x-f_y,b_-,c_-$. In $J$ the three diagonal entries agree with those of $H,b,c$. The first row is $(p,\|b\|^2,\|c\|^2)$, because on a private part only one root projects nontrivially. Its remaining off-diagonal entry is $-(b,c)$ since only products between opposite private parts can survive.

For a sum $W$ of weighted vectors in one context define $T=2(\Pi_i+\Pi_j)-I$ using the two opposite contexts. On every individual vector $\|Tf_i\|^2=p_i$ by triangle freedom, and $T\psi=3\psi$. If at most $s$ events remain outside $W$, Cauchy gives
$$
s(1-\|W\|^2)\ge\|T(\psi-W)\|^2
=9-17\|W\|^2+8(\Pi_iW,\Pi_jW).
$$
For $H$, $(\Pi_B H,\Pi_C H)=(b,c)$, since the common spans kill the entire opposite lists. Taking $W=H,K$ and $s=8,4$ gives
$$
9p-1-8(b,c)\ge0,\qquad 13q-5-8(V,Z)\ge0.
$$

The [small integer matrices](common.py) $M,N$ of orders eight and three have positive leading pivots. They yield the identity
$$
\operatorname{tr}(MG)+\operatorname{tr}(NJ)
+491[9p-1-8(b,c)]+406[13q-5-8(V,Z)]=-1.
$$
This contradicts positivity. For the entries of $G$, the state products of $V,Z$ are $q$ and their products with $K$ are their own squared norms. The state product of $b$ is $p-(H,K)$ since the common $B$ cell sums to $K$. Those of $c,d$ sum to $p$. Each of $b,c,d$ pairs with $H$ to its squared norm. Further, $(H,V)=(H,K)$ and $(H,Z)=0$. The vector $K$ is orthogonal to $b,c,d$ and $Z$ is orthogonal to $c,d$. Finally $d$ is orthogonal to $b,c$. The check leaves the remaining products free.

Run `python3 -B -S common.py`. It verifies positive pivots, expands all sixteen coefficients including the constant, and checks the four rational comparisons above. No solver or external certificate file is used.

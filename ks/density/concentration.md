# A uniform lower bound on the overlap excess

Let $x$ be any root of a four-basis configuration whose nonorthogonality graph is $K_4$-free. For a basis $A$ other than the one containing $x$ put
$$
v_i=3|\langle x,i\rangle|,\qquad E_A=\sum_{i\in A}v_i-9=\sum_{i\in A}v_i(1-v_i).
$$
Every $v_i$ is at most 1 by the common-neighbour projection estimate. We claim the three numbers $E_A,E_B,E_C$ have sum strictly above $.6$. Summing over the $4d$ roots then gives $6X>2.4d$ and hence $X>2d/5$.

Suppose otherwise. Order the other bases by increasing $E$, so $u=E_A\le.2$ and $E_B\le.30-u/2$. In $A,B$ call entries with $v_i\ge.5$ heavy. In each basis there are exactly nine heavy entries. Indeed their total deficit $1-v_i^2$ is at most $3E<1$, while the sum $W$ of $v_i^2$ on the light entries is at most $E<1$. Since the sum of all $v_i^2$ is 9, the heavy deficit equals $W$.

Each heavy entry is at least $\sqrt{1-W}$. Consequently
$$
E\ge \sqrt{W}-W+W\frac{\sqrt{1-W}}{1+\sqrt{1-W}}=\sqrt{W}+\sqrt{1-W}-1.
$$
This gives $W\le(1-\sqrt{1-(2E+E^2)^2})/2$. Write $W_A,W_B$ for the light squared sums. Use any applicable row of this table. The last column is a guaranteed number of heavy entries $y$ in $B$ with $a=v_y\ge.987$, by $n=9-\lfloor W_B^{\mathrm{upper}}/(1-.987^2)\rfloor$.

| Interval for $u$ | Upper $W_A$ | Upper $W_B$ | $n$ |
|---|---:|---:|---:|
| $[0,.10]$ | .012 | .139 | 4 |
| $[.10,.14]$ | .023 | .110 | 5 |
| $[.14,.18]$ | .041 | .071 | 7 |
| $[.18,.20]$ | .0511 | .058 | 7 |

Select $n$ such entries $y$. Let $R_x,R_y$ denote the sums of squared scaled overlaps from $x,y$ into their common neighbours in $A$. Expansion in that basis gives $R_xR_y\ge9a^2$. The analogous two sums in the other remaining basis add to at least $6a$. By the residual common-neighbour estimate all four sums add to at most $18-6a$. Therefore
$$
R_x+R_y\le18-12a,\qquad R_x\le 9-6a+\sqrt{(9-6a)^2-9a^2}.
$$
The last expression is below 3.92 since $a\ge.987$. Four heavy neighbours in $A$ would give $R_x\ge4-W_A$. On the other hand two cannot supply the scaled amplitude $3a$ since the total light $v_i$ in $A$ is at most $2E_A\le.4$. Thus each selected $y$ sees exactly three heavy entries of $A$, say $S_y$. Each heavy entry in $A$ sees at most four heavy entries of $B$ by the reverse degree bound. Indeed its scaled modulus is at least $\sqrt{1-.0511}>.973$, so the bound above is below $4.4<5-W_B$.

Put $w_y=\sum_{i\in S_y}(1-v_i^2)$ and let $t_y$ be the sum of $v_i^2$ over light common entries in $A$. Let $b_y$ be the sum of $v_i\cdot 3|\langle y,i\rangle|$ on all light entries of $A$. Then
$$
(b_y-t_y)^2\le18 t_y(1-a).
$$
Indeed, the sum of squared differences $(v_i-3|\langle y,i\rangle|)^2$ over all common entries in $A$ is at most $R_x+R_y-6a\le18(1-a)$ by expansion. Apply Cauchy with the vector of light common entries. Therefore
$$
\sum_y b_y\le nW_A+\sqrt{9.1 nW_A W_B},\qquad \sum_y w_y\le4W_A,
$$
where $y$ ranges over the selected entries. We used $\sum_y(1-a)\le W_B/1.987$ and the degree bound on the $A$ side.

Use [the simplex estimate](../../search/unequal/SIMPLEX.md) at just the selected set $S_y$, allowing the omitted neighbours. Write $f_i=P_i x$ for the projection of the root onto ray $i$. Interchange the names of parts $B$ and $C$ in the simplex estimate so that its distinguished event $c$ is our $y\in B$. Take $(x,y,\lambda)=(1,1,5/4)$ in its parameter notation, $q=a^2/9$, $r=\sum_{i\in S_y}v_i^2/9$. The same squared norm proves
$$
38r+33q\le16+42\left(q-\sum_{i\in S_y}\operatorname{Re}\langle f_i,f_y\rangle\right).
$$
Indeed set $p=\sum_{i\in S_y}\operatorname{Re}\langle f_i,f_y\rangle$. The two affected identities in the norm expansion now give $p$ and $r-p$ instead of $q$ and $r-q$. The coefficient of $p$ in the squared norm is $-2\lambda(1+\lambda-g_C)=-21/8$, and the original three-neighbour inequality multiplies the squared norm by 16. All orthogonality cancellations still hold since $S_y$ consists of neighbours of $y$. Drop the nonnegative collision term. The expression in parentheses is at most $ab_y/27$ by the definition of $b_y$. Thus $3\le38 w_y+33(1-a^2)+14a b_y$. Summing gives
$$
3n\le152W_A+33 W_B+14\left(nW_A+\sqrt{9.1 n W_A W_B}\right).
$$
Substituting the four rows in order gives right sides below $10.54,13.49,18.63,20.78$ respectively, each strictly below $3n$. This proves the claim.

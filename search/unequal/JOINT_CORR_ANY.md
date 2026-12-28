# Common-neighbor correlation with unrestricted degrees

Use [joint_corr_any.apply(s)](joint_corr_any.py) in a maximal
triangle-free extension at $(10,10,11)$. This extends the
[common-triple argument](JOINT_CORRELATION.md) to larger intersections,
uses the sizes reached by the common list and varies the coefficient
on degrees. The bounds hold over both fields and in every dimension.
There are no new variables.

Fix a physical order $A,B,C$ with sizes $a,b,c$. Let $d,e,f$ bound
the degrees towards $B$ from $A$, towards $A$ from $B$ and towards
$C$ from $B$, respectively. The code uses the largest degree of each
kind among the root profiles. Lists within one context towards another
are distinct by the merger argument in the linked note.

## Counting within one common list

For a pair $i,j$ in $A$, let $V=N_B(i)\cap N_B(j)$ and $m=|V|$.
Retain only $m\ge3$. For $v\in C$ let $z_v=|V\cap N_B(v)|$. At least
$L$ of the $z_v$ are nonzero, where
$$
L=\max\left(0,\max_{x\in\{i,j\}}\{c-d_C(x)-(d_B(x)-m)f\}\right).
$$
Indeed, the $B$-neighbors of $x$ must reach all its $C$-nonneighbors
by maximality. Those outside $V$ can reach at most $(d_B(x)-m)f$.

Choose $k$ integral and $\lambda=1$ or $2$. Assign to a pair $u,w$
in $B$ the nonnegative weight
$$
W(u,w)=\big[k+\lambda(d_C(u)+d_C(w))-4m_C(u,w)\big]_+.
$$
The sum of these weights on pairs in $V$ is at least
$$
k\binom m2+\sum_{v\in C}
 \left(\lambda(m-1) z_v-2z_v(z_v-1)\right).
$$
Define $F_\lambda(z)$ to be zero for $z<3$, and for $z\ge3$ define
$F_1(z)=z(z-1)$ and $F_2(z)=4$. Adding $F_\lambda(z)$ to each
summand in parentheses leaves a nonnegative quantity.

* For $\lambda=1,m=3$ this quantity is two at $z=1$. The number of
  ones is at least $2L-mf$, because $\sum z_v\le mf$.
* For $\lambda=1,m\ge4$ it is at least $m-z$ for $z>0$.
  Indeed at $z=1,2$ it is $m-1,2(m-3)$ respectively and at
  $z\ge3$ it is $z(m-z)$.
* For $\lambda=2$ it is at least four for $z>0$. It is
  $2z(m-z)+F_2(z)$.

The resulting lower bound on the sum after addition, including the
constant term, is
$$
R(i,j)=k\binom m2+
\begin{cases}
2[2L-mf]_+ &\lambda=1,\ m=3,\\
m[L-f]_+ &\lambda=1,\ m\ge4,\\
4L &\lambda=2.
\end{cases}
$$
This remains valid for negative $k$. For example, with $m=3$ and
$d_B(i)=3$ we have $L=c-d_C(i)$, since $V$ is the whole list of $i$.

## Upper bound for the added terms

Mark one endpoint $i$ of the row pair and fix $v\in C$. Put
$h=m_B(i,v)$ and $Z=\min(h,d-1)$. For any partner $j$ its value of
$z_v$ is at most $Z$ by distinctness of the lists in $A$. If $Z<3$
there is no charge. Otherwise $i,v$ are nonadjacent by triangle
freedom, and every contributing $j$ is also a nonneighbor of $v$.
There are at most $n=a-1-d_A(v)$ such partners. Their $z_v$ sum
is at most $I=\min(nZ,h(e-1))$ by counting the contacts of the
$h$ common members of $B$ besides $i$.

Each triple among these $h$ has at most $u=\max(0,e-2)$ further
common $A$-neighbors besides $i$. Otherwise the three lists toward
$A$ would coincide. When $A,B$ are both tens, reduce $u$ to at
most two by the [three-by-four exclusion](THREE_BY_FOUR.md), and
to at most one if $d,e\le4$ by the
[three-by-three exclusion](THREE_BY_THREE.md).
Thus $\sum_j\binom{z_v}{3}\le u\binom h3$.

Use the following upper bounds $P_\lambda(i,v)$ on the total
charge at this marked pair. They are zero if $Z<3$. Otherwise put
$I=qZ+r$ with $0\le r<Z$. Then
$$
\begin{aligned}
P_1 &=\min\left(qZ(Z-1)+F_1(r),\,6u\binom h3\right),\\
P_2 &=4\min\left(\lfloor I/3\rfloor,n,u\binom h3\right).
\end{aligned}
$$
The first line uses discrete convexity of $F_1$, whose successive
differences start $0,0,6,6,8,\ldots$, and
$F_1(z)\le6\binom z3$. The second counts contributions of size four.

Finally sum over all retained $A$ pairs. A given $B$ pair can occur
in at most $\binom{m_A(u,w)}2$ such common lists and each added
term was counted twice by marking. We obtain
$$
2\sum_{\{i,j\}\subset A,\,m_B(i,j)\ge3} R(i,j)
\le 2\sum_{\{u,w\}\subset B}\binom{m_A(u,w)}2 W(u,w)
+\sum_{i\in A,\,v\in C}P_\lambda(i,v).
$$
Average over physical orders preserving sizes as before.

## Checks

Run `python3 -B -S control_corr_any.py`. The check tests the scalar
inequalities over the full range of intersection sizes and evaluates
the count rows on H33 and two explicit cyclic graphs. For the latter,
take three copies of the residues modulo $3t-1$ with $t=4,6$.
Offsets from the first to either other copy are $0,\ldots,t-1$,
and those from the second to the third are $t,\ldots,2t-1$.
These graphs are controls for maximality and counting alone.
No quantum realization is asserted for them. The extra three-by-three
and three-by-four bounds for two tens use their own certificates.

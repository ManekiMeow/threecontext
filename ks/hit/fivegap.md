# A uniform dimension gap for five additional cliques

**Theorem (computer-assisted).** Let $G$ prescribe orthogonality on
four disjoint cliques of size $d\le10$. Suppose no transversal avoiding
the prescribed edges hits five specified $d$-cliques simultaneously.
The five may overlap and the starting vertex is free. For rank-$r$
projections in dimension $D$ respecting $G$,
$$
 \boxed{\quad D/r>d+\frac{21-2d}{471}.\quad}                 \tag{1}
$$
This includes extra zeros and repeated projections. For instance
$D/r>10+1/471$ at $d=10$. The size of the gap is independent of $r$.
If some vertex belongs to three specified cliques, the [two-row
bound](hidden.md) gives the stronger $D/r>d+(83-8d)/447$ by choosing
that vertex. Any missing slots in the two-row test can be filled
with other covers.

In particular, the bound applies to an uncolourable graph whose
$d$-clique incidence rows add at most five independent constraints
beyond those already satisfied by every transversal. Take actual
generators of the quotient as in [Corollary 5.29](../../RESULTS.md)
and pad with cover rows to reach five. This is a sufficient condition
for (1). The unrestricted number of constraints remains a separate
problem.

## Allowing unused dimensions in the five-row identity

Assume every vertex belongs to at most two of the five rows. Put
$s=D-dr$, and let $E_C,E_R$ be the sums of unused projections over
the four covers and the five specified rows respectively. These
positive operators have traces $4s,5s$. Let $O,L,M$ be the sums of
the projections of the vertices used zero, one and two times. Then
$$
 O+L+M=4I-E_C,\qquad L+2M=5I-E_R,\qquad
 O=A+E_R-E_C,\quad A=M-I .
$$
No three different doubly used vertices are pairwise in contact.
Two of their three label pairs share a label. Thus, exactly as in
[the five-row argument](five.md),
$$
 \operatorname{tr}(A^3-A)=0 .
$$
We now need a quantitative version of the mutual orthogonality of
omitted vertices. We claim
$$
 F=\operatorname{tr}(O^2-O)\le\tfrac{49}{2}s.             \tag{2}
$$

Match eigenvalues $x_i$ of $O$ and $y_i$ of $A$ in decreasing order.
We have $0\le x_i\le4$ and $-1\le y_i\le3/2$, using $2M\preceq5I$.
The ordered eigenvalues of $A+E_R=O+E_C$ dominate both lists by the
min-max principle. Subtract the list for $A$ or for $O$ and sum to get
$$
 \sum_i(x_i-y_i)_+\le5s,\qquad \sum_i(y_i-x_i)_+\le4s.
$$
For such scalars $x,y$,
$$
 x^2-x-\tfrac12(y^3-y)
 \le\tfrac92(x-y)_++\tfrac12(y-x)_+.
$$
Indeed, for $x\ge y\ge0$ the left side equals
$(x-y)(x+y-1)-y(y-1)^2/2$. For $y<0$, use $y^3-y\ge0$
and $x^2-x\le3x$. For $x<y$ subtract $(y-x)/2$ from the left
side, giving $x^2-x/2-y^3/2\le-x(x-1)^2/2$. Summing proves (2).

## At a vertex in two rows

Such a vertex exists because there are $5d$ memberships on $4d$
vertices. Fix one, called $v$. Intersect its range with the spans of
the three other covers and the three specified rows missing it.
The intersection projection $W$ has rank $q\ge r-6s$ and
$E_CW=E_RW=0$. If (1) fails, $q>0$.

In the other covers keep vertices whose projections have nonzero
product with $W$. Write $O_i,L_i,M_i$ for their sum projections
within each cover $i$ by membership count. The $M_i$ are mutually
orthogonal because their vertices each use two of the three missing
labels. Put $B=\sum_i O_i$ and $H=\sum_i M_i$. Then
$$
 (O_i+L_i+M_i)W=W,\qquad (H-B)W=0 .
$$
Indeed $MW=W+HW$ and $OW=BW$. Any contact triangle of retained
vertices in the three covers carrying at least three memberships
would hit the three missing labels. Its vertices cannot share a
label, so together with $v$ they would give a forbidden transversal.
The corresponding triple traces vanish.

The [integer check](check.py), test **fivegap**, gives
$$
 T+7f>\tfrac{21}{2},\qquad
 T=D/q,\qquad f=\operatorname{tr}(B^2-B)/q .              \tag{3}
$$
It uses the trace rules of [the grouped test](README.md) with $W$,
the three retained cover rows, codes $0,1,7$ for $O_i,L_i,M_i$
in each cover, and additional projections $H,I-H$. Multiply the
second displayed identity at $W$ by up to two letters and trace.
Allow contacts between omitted groups. No pair overlap cap is used.
After averaging over the three covers, $f$ is six times the normalized
trace of the product of groups with codes 0 and 8. Under failure of
(3), $T\le11$ suffices for rounding because $f\ge0$. The integer upper
bound on the sum of squares is $-307823105917176082$. Reproduce it
with `python3 -I ks/hit/check.py` using [fivegap.xz](fivegap.xz).

Every term of $\operatorname{tr}(B^2-B)$ is an overlap from
$\operatorname{tr}(O^2-O)$ after expansion over ordered pairs of
distinct vertices. Each term is nonnegative. Substituting (2) in
(3) therefore gives
$$
 \tfrac{21}{2}(r-6s)\le\tfrac{21}{2}q
 < D+7F\le dr+\bigl(1+7\cdot49/2\bigr)s .
$$
This is (1). $\square$

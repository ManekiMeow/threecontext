# The two compulsory splits cannot belong to different survivors

**Theorem 93.1.** In the setting of [§92](one-per-path.md),
if there are exactly two splits in $J$, they are on the
two copies of **one** survivor interval. Here we count only
interior cuts by lines of $J$ on the copies of its two
survivors, as in §78.

Suppose instead that there is one split per survivor, denoted
$i,j$. Write $w_k=\sec d_k$, $t_k=(1+w_k)/2$. Let $F_k,G_k$
be the contributions to $T$ from the untranslated and middle
copies, respectively, each including one denominator
$\cos d_k$. One of $F_k,G_k$ equals one. The other is at most
$t_k<w_k$. By §§77–80,
$$
 \max(w_i,w_j)\le T\le F_iG_iF_jG_j\le t_i t_j,\qquad
 T<8/5 .
$$
Only the two split factors are used for this bound. In
particular no assumption on the spare rays is needed.

## All four cross choices must fail

Restrict to the pairs of $J$. Their clauses alone are
inconsistent by strong connectivity. Each of the four
survivor endpoints has squared height at least $1/T>5/8$.
It cannot have a conflict back to itself using just pairs
at poles, since at most six such lines exist and §12 gives
an upper bound below $49/100$ for such a conflict, as in
[§91](two-active-bases.md).

Thus **each** choice of one endpoint from each survivor
pair has a contact chain between them using only pole
pairs of $J$ internally. Otherwise the two choices extend
by the implication argument of §12. This includes a direct
perpendicularity as a chain of one step.

Fix an endpoint $v$ in $i$. Follow the chain to $L_j$,
pass across the pair to $R_j$, and follow the other chain
back to $v$. The contacts have cosine product
$H_v^2\cos d_j$. This is an odd walk as in §77, with the
only nontrivial pair passage across the untranslated copy
of $j$. Thus the product of the contact cosines is at most
$P_J/(\cos d_j F_j)$. It follows that
$$
 H_v^2\le \cos^2 d_i\,T/F_j .
$$
This holds for both endpoints, so $w_i F_j\le T$. If the
split in $j$ were on the untranslated copy, $G_j=1$ would
give $T\le t_i F_j<w_i F_j$. Thus **both splits are on the
middle copies**.

## Following a cross chain on the oriented circle

Such a chain from $v$ to $w$ gives a walk of short steps
from $r_v$ to $-r_w$ on the horizontal unit circle. Indeed
each internal pole pair has opposite directions, so flipping
sign at a contact cancels the reversal in that pair. The
cosines of the steps multiply to $H_v H_w$. The walk covers
one of the two arcs between its endpoints, even if it
backtracks. Whenever an entire copy of an interval lies on
that arc, its subdivided cosine product therefore bounds
the contribution from crossing it, by inserting all cuts
of $J$ as in §77.

By the bound $T\le t_i t_j$, both $w_k\ge(3T-1)/(T+1)$.
Put $C=(T+1)/(3T-1)$. An untranslated copy contributes at
most $C$ to the contact product, and a middle copy at most
$(1+C)/2$. Crossing a full untranslated copy and a disjoint
copy of the other interval is impossible, because
$$
 H_v H_w\ge1/T>C(1+C)/2.
$$
The strict inequality reduces to
$(T-1)(-2T^2+5T-1)>0$ for $1<T<8/5$.

Start $L_i$ at angle zero and choose the cyclic sense so
that $j=i+1$ or $i+2$. Write $p$ for the advance modulo
a quarter-turn from $L_i$ to $L_j$ in slot order. Thus
$d_i\le p$ and $p+d_j\le\pi/2$. The copies are intervals
starting at $0,p$ with lengths $d_i,d_j$, repeated every
quarter-turn. The untranslated copies repeat every half-turn.

* If $j=i+1$, the angle of $L_j$ is $3\pi/2+p$. Use the
  chain from $L_i$ to $L_j$. The increasing arc from zero
  to $\pi/2+p$ contains the untranslated $i$ and the middle
  $j$ at $p$. The decreasing arc contains the middle $i$
  at $3\pi/2$ and untranslated $j$ at $3\pi/2+p$.
* If $j=i+2$, the angle of $L_j$ is $\pi+p$. Use the
  chain from $R_i$ to $L_j$. The decreasing arc from
  $\pi+d_i$ to $p$ contains the untranslated copies at
  $\pi$ and $p$. The increasing arc to $2\pi+p$ contains
  the untranslated copies at $\pi+p$ and $2\pi$.

Both choices contradict the contact bound. This proves the
theorem.

# A free pair away from the two shared rays

Use [§114](two-shared.md) at separation seven. Let
$T=\tan d\ge1$ in this note. Call the projection lines
of $A,B$ the even lines and their respective perpendiculars
the odd lines. A free pair is a required pair at a pole
with neither member among the thirteen survivor rays.

**Theorem 115.1.** Some free pair has projection line
different from **both** even lines. More precisely an
obstruction at one of two specified quadrants must use
a free pair there or have a free pair active there.

## Two tests

Keep $x=0$. Put $P_0$ at horizontal angle zero and take
the quadrant $(\pi,\tfrac32\pi)$ rotated forward by an
arbitrarily small generic amount. Its four occurrences
are
$$
 R_1,\ Q_3,\ R_4,\ P_3 .
$$
Choose all four and take $R_2$ opposite. These hit all
five bases. In the two quadrants the only further survivors
are $P_1,Q_1$, opposite the four. This follows from the
angles of §114, including at equal third-member residues.
Both odd lines and neither even line are active.

Select poles as in [§21](quadrant-implications.md), and
in each active pair take the member in the quadrant unless
the pair is already met. The only possible conflict is
with $R_2$. Write $Z_i$ for the height of $R_i$.

* $R_1$ and $R_2$ are distinct members of two bases through
  $B$. They cannot be perpendicular, since that would
  identify the bases.
* $R_2$ and $R_4$ have horizontal product
  $-\cos(s_4-s_2)\le-S$. For either ray
  $Z_i^2=\sin s_i\cos(d+s_i)/S\le(1/S-1)/2<S$,
  since $S\ge1/\sqrt2$. They cannot contact.
* A contact on the $P_3$ direction needs height
  $\sin(d+s_2)/Z_2=T(X_2+1/X_2)$. This exceeds
  $X_3\le X_2$ and also exceeds $1/X_1=T/X_2$.
  Thus neither $P_3$ nor a mate of $P_1$ works.
* On the $Q_3$ direction the necessary height is
  $\cos s_2/Z_2=K\cot s_2=T(K+1/K)$. This exceeds
  $1/Y_1=X_3/S\le1/K$, excluding a mate of $Q_1$.

Consequently in the absence of an active free pair the
only remaining way to fail is $Q_3\perp R_2$, which gives
$$
 \frac{C}{H}=T(K+1/K),\qquad
 \frac{H}{K}=\frac{C}{T(1+K^2)}<1.
$$
Here $C$ is $\cos d$. The list is exhaustive because any
active pair using an original ray has that ray in one of
the two quadrants. A pair containing one of the five
choices needs no further selection.

Reflect the configuration by reversing slots via
$t\mapsto11-t$, interchanging the two blocks. This preserves
$d$, interchanges $H,K$ and exchanges $R_2,R_4$. The second
test has four choices $R_0,P_1,R_2,Q_1$ against $R_4$.
Without an active free pair it requires $K/H<1$.
This is incompatible with the first test. Neither test
activates an even line, proving the result.

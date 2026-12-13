# Four parameters for two shared rays

Work over the reals with five survivors at $x$ and just
thirteen distinct rays in their union. Choose the repeated
ordering of [Corollary 111.3](large-columns.md). Slots
$t$ have angular indices $4t\bmod15$. Moving one slot
advances the horizontal direction by one right angle plus
the spacing at that slot. The spacings sum to $\pi/2$.

**Theorem 114.1.** Up to an orthogonal transformation the
surviving rays are determined by at most four continuous
parameters in either of the two separations. Put the two
blocks at slots $0,\ldots,4$ and $j,\ldots,j+4$, where
$j=5+m$ and $m=1,2$. Write $P_i,Q_i$ for their members
in order, $X_i,Y_i$ for the positive heights and
$$
 P_0=P_4=A,\qquad Q_0=Q_4=B,\qquad
 H=X_0=X_4,\qquad K=Y_0=Y_4 .
$$
Let $d$ be the sum of spacings from slot 0 up to slot $j$
(excluding the spacing out of $j$), and put
$C=\cos d$, $S=\sin d$, $T=\tan d$. Then $0<d<\pi/2$.
The following are necessary.

| $j$ | parameters | restrictions |
|---|---|---|
| 6 | $d,H,X_2,X_3$ | $HK=C$, $X_1=HT\ge X_2\ge X_3\ge H$, hence $d\ge\pi/4$ |
| 7 | $d,H,K,X_3$ | $X_1=C/K\ge H$, $X_2=S/K\ge X_3\ge H$, hence $HK\le\min(C,S)$ |

## Reconstruction

In column $i$ (slots congruent to $i$ modulo five) let
$R_i$ be the third member alongside $P_i,Q_{i-m\bmod5}$.
The two blocks use distinct classes. Each third member
uses a class different from both, since the three classes
in a basis are distinct.

* For $i<m$, the slots are $i,5+i,10+i$ in the order
  $P,R,Q$. Write $r_i\in(0,d)$ for the spacing sum to $R$
  from $P$. Their directions relative to $P$ are
  $0,\pi/2+r_i,\pi+d$. Thus
  $X_iY_{i+5-m}=C$ and $X_i^2=C\sin r_i/\sin(d-r_i)$.
  The $r_i$ are nondecreasing, so the $X_i$ are too.
* For $i\ge m$ the order is $P,Q,R$. The relative
  directions are $0,\pi/2+d,\pi+d+s_i$, where
  $s_i\in(0,\pi/2-d)$ measures the spacing from $Q$ to $R$.
  Thus $X_iY_{i-m}=S$ and
  $X_i^2=S\cos(d+s_i)/\sin s_i$. Now the $s_i$ are
  nondecreasing and the $X_i$ nonincreasing.

These products give the table, determining all the $Y_i$
as well. The $P$ directions are successive quarter-turns,
as are the $Q$ directions starting $j\pi/2+d$ from $P_0$.
Each $R_i$ is the unique common perpendicular. In particular
for $j=6$, equality $d=\pi/4$ forces the last four columns
to be quarter-turn copies of a single basis. The first
column remains a separate obligation.

## A test for three consecutive-slot contacts

**Proposition 114.2.** There are three steps $R_i,R_{i+1}$
within the two groups $i<m$ and $i\ge m$ combined. Set
$$
 L(t)=\frac{1+\sqrt{1+4t^2}}{2t}.
$$
For the first group take $w=X_{i+1}/X_i$, $t=1/T$.
For the second take $w=X_i/X_{i+1}$, $t=T$. At each
step the inner product is nonpositive exactly for
$w\ge L(t)$, with orthogonality at equality.

Indeed take horizontal coordinates along $P_i$ and its
positive quarter-turn, and scale each $R_i$ to vertical
coordinate one. Its horizontal part is respectively
$$
 (-X_i,T^{-1}(X_i+1/X_i)),\qquad
 (-X_i,-T(X_i+1/X_i)).
$$
Rotating the next pair of coordinates by a quarter-turn
gives inner product $1-t(w-1/w)$, proving the claim.
The ratios telescope to $C/(HK)$ and $S/(HK)$ in the
two groups, counting an empty product as one.

* At separation six, $k$ nonpositive steps require
  $T\ge L(T)^k$. Even one requires $T\ge\sqrt 2$.
  Three direct contacts force $T=\varphi^{3/2}$ for
  $\varphi=(1+\sqrt5)/2$, since $T=L(T)^3$ gives
  $L(T)^4-L(T)^2=1$.
* At separation seven, three direct contacts require
  $C/(HK)=L(1/T)$ and $S/(HK)=L(T)^2$. Hence
  $T L(1/T)=L(T)^2$. This fixes $T$ uniquely, as the
  left side increases from zero to infinity and the
  right decreases from infinity to one.

These are necessary conditions on the indicated contacts.
An indirect chain through pole pairs can behave differently.

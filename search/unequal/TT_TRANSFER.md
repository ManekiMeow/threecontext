# Two invertible matrices of paths between tens

**Theorem.** In any positive three-context GHZ realization let $A,B$
be the isometries of two tens and $C$ the full orthogonal projection
of the third context, of **arbitrary size**. All dimensions and both
fields are allowed. On the complements of the state coordinates put
$$
T=A^*B,\qquad K=A^*CB,\qquad M=A^*(I-C)B,\qquad F=2K-T .
$$
Each matrix acts between two nine-dimensional spaces. We have
$$
\boxed{\sigma_{\min}(K)>1/500000,\qquad
       \sigma_{\min}(M)>1/\sqrt{288},\qquad
       \sigma_{\min}(F)>1/\sqrt{72}.}
$$
In the full ten-by-ten matrices, $K$ and $F$ preserve the state.
The full $M$ kills the state, and **every nine-by-nine minor of it
has absolute value greater than $0.00008$**.

Some consequences are worth recording.

* Each of the two tens has all nine off-state principal cosines
  against the third span strictly between $1/500000$ and
  $\sqrt{287/288}$. In particular both meet the third span only
  on the state, and the dimension is at least the third size plus
  nine. At $(10,10,11)$ in dimension 20 the residual maps from
  both tens onto $C^\perp$ are isomorphisms off the state.
* Within the third span, the sectors orthogonal to the respective
  tens have every principal cosine greater than $1/500000$.
  This includes the two lines at $(10,10,11)$.
* The two tens are joined by ten vertex-disjoint paths of length
  two through the third context. Together with a perfect matching of
  direct edges they form disjoint cycles of lengths divisible by
  three and at least six, covering the tens.
* Eight common trine planes are impossible with two tens and any
  third size. Thus rank one of the frame defect on a ten would
  force exactly seven common trine planes.

## A trace budget with a matrix identity

Phase the unit events towards the state $\psi$ so that
$A^*\psi=\sqrt p$, $B^*\psi=\sqrt q$ with $p,q$ the probability
vectors. Off-state matrices are extended by zero on the state when
used in event coordinates. Write
$$
S=2(AA^*+BB^*+C)-3I-3\psi\psi^*,\qquad D=A^*SB .
$$
Then $S\psi=0$. On a column $g_i$ of $A$ the two vectors $BB^*g_i$
and $Cg_i$ are orthogonal by triangle freedom, so
$(2BB^*+2C-I)g_i$ has norm one and state component $3\sqrt{p_i}$.
Therefore $\delta_i=\|Sg_i\|^2=1-9p_i$.
Similarly $\epsilon_j=1-9q_j$ gives the squared norms in $SB$.
Both lists sum to one, so $\|SA\|_F^2=\|SB\|_F^2=1$.

On state complements $D=T+2K$, $F=A^*(2C-I)B$ is a contraction, and
$$
(SB)^*SB=I-F^*F+D^*D,\qquad
(SA)^*SA=I-FF^*+DD^*. \tag{1}
$$
For instance, expanding the square of $2AA^*+2C-I$ between $B^*,B$
gives $I+4(T^*K+K^*T)$, as does the first right side.
Thus for $d=\|D\|_F$,
$$
\operatorname{tr}(I-F^*F)=1-d^2,\qquad
\sigma_{\min}(F)\ge d>1/\sqrt{72}. \tag{2}
$$
The last strict inequality is the [two-ten compression bound](Q_UPPER.md).
The first inequality follows by bounding the largest eigenvalue of
$I-F^*F$ by its trace.

## The path difference and its minors

Since $M=(D-3F)/4$, every unit vector $v$ gives
$\|Mv\|\ge(3\|Fv\|-\|Dv\|)/4\ge d/2$. For the determinant, (2) also
gives $|\det F|\ge d$ since the product of the nine squared singular
values is at least one minus the sum of their shortfalls from one.
Put $Z=F^{-1}D$, with $\|Z\|_F\le1$. Its eigenvalues $z_j$ satisfy
$\sum |z_j|^2\le1$ by Schur triangularization. The function
$\log(1-\sqrt x/3)$ is decreasing and convex on $[0,1]$. Thus
$$
|\det M|\ge (3/4)^9d\prod_j(1-|z_j|/3)
\ge(3/4)^9d(8/9)^9=(2/3)^9d.
$$
Here and throughout the determinant of a restricted map uses orthonormal
bases. The full matrix has adjugate $\alpha\sqrt q\,(\sqrt p)^*$
with $|\alpha|=|\det M|$ by adjoining the state coordinates. Each
minor therefore exceeds $(2/3)^9(0.027)/\sqrt{72}>0.00008$ in
absolute value by the [probability floor](TT_HIGH_STRICT.md).

## A row with four or more contacts

We need a local lower bound for $2\operatorname{Re}(DK^*)_{ii}$.
Some event has degree at least four towards the other ten by
[Theorem 3.22e](../../exclusions/96-subcubic-independent.md).
Exchange the tens to put it in $A$, which takes adjoints of the
restricted maps and preserves the conclusions. Let its neighbours
in $B$ be $N$, with $m=|N|$, and put $L=\sum_{j\notin N}\epsilon_j$.
Then
$$
2\operatorname{Re}(DK^*)_{ii}
=\sum_{j\notin N}|D_{ij}|^2+p_i(m-4+L). \tag{3}
$$
Indeed $2K=D-T$. For the product with $D$ we may restore the state
term of $T$, since $D$ kills that direction. On $N$, $D_{ij}$
equals the full overlap minus $3\sqrt{p_iq_j}$ by triangle freedom.
Off $N$ the full overlap vanishes. The contact contribution to
$DD^*-DT^*$ is $9p_i\sum_{j\in N}q_j-3p_i$ by the state equation.

If $m=4$, the six missed columns have $L>0.035$.
This is the [same-parity trace bound](TT_PRINCIPAL_TOP.md) with
the six columns partitioned by parity of degree, regardless of the
actual degrees. In detail the lower estimate $5+\sqrt{1-L}$ and
upper estimate $F(k)+F(6-k)$ in that note apply to any split by
parity, and the last row of its table checks all seven choices of $k$.
Thus for every $m\ge4$ the right side of (3) exceeds
$0.027\cdot0.035=0.000945$.

## Ruling out a small two-step singular value

Let $Kv=e w$, $K^*w=e v$ for unit singular vectors perpendicular
to the respective states, with $0\le e\le1/500000$. Put
$$
\alpha=w^*Dv,\qquad \eta=2e-\operatorname{Re}\alpha,\qquad
r^2=8e\eta .
$$
As $4K=F+D$,
$$
\|Fv\|^2-\|Dv\|^2=\|F^*w\|^2-\|D^*w\|^2=8e\eta .
$$
These differences are nonnegative by (2), and
$\eta=\operatorname{Re}(w^*(F-D)v)/2\le1$. If $e=0$ we can choose
the phase of $w$ to ensure $\eta\ge0$. Thus $r\le0.004\sqrt\eta$.
From (1), the four squared Frobenius norms below satisfy
$$
\begin{aligned}
\|SB(I-vv^*)\|_F^2&=\|SA(I-ww^*)\|_F^2=r^2,\\
\|D(I-vv^*)\|_F^2&\le r^2,\qquad
\|(I-ww^*)D\|_F^2\le r^2 .
\end{aligned}
$$
For the first line subtract the squared norm in the displayed
direction from the total one. For the second use
$d^2-\|Dv\|^2\le\|Fv\|^2-\|Dv\|^2$ and its adjoint.

Split $DK^*$ along $v$ and its complement. Since
$\|K(I-vv^*)\|\le(1+r)/4$, the left side of (3) is at most
$$
2e+r(1+r)/2\le0.002012 . \tag{4}
$$
If $m\ge5$ this is impossible as $p_i>0.027$. Thus $m=4$.
If $\delta_i\le0.45$, already $0.035p_i\ge0.035(0.55)/9>0.002012$.
We may therefore take $\sqrt{\delta_i}>0.67$.
Also $\eta>0.2$, since otherwise $r<0.00179$ and (4) is below
$0.000945$.

The first line of norm estimates, restricted to column $i$ and
to the missed columns respectively, gives
$$
|w_i|\ge\sqrt{\delta_i}-r>0.666,\qquad
\|v_{N^c}\|\ge\sqrt L-r>0.183 .
$$
Indeed approximate $SA$ by $(SAw)w^*$ and $SB$ by $(SBv)v^*$.
The second line gives $\|D-\alpha wv^*\|_F\le2r$ by the triangle
inequality. Hence the missed part of row $i$ of $D$ has norm greater
than
$$
(\eta-0.000004)(0.666)(0.183)-0.008.
$$
For $0.2<\eta\le0.34$ this exceeds $0.016$, while (4) is below
$0.00118$ since $r<0.00234$. But (3) then exceeds
$0.000945+0.016^2>0.00118$. For $\eta>0.34$ the norm exceeds
$0.033$, so (3) exceeds $0.000945+0.033^2>0.002012$. Both
contradict (4), proving the claim about $K$.

## Consequences

The maps $CA,CB$ have full column rank with every singular value
greater than $1/500000$, by factoring the full two-step map
$(CA)^*CB$ and using contraction. Likewise on state complements
$(I-C)A,(I-C)B$ have every singular value at least $d/2$ by the
result for $M$. Thus each off-state mixed cosine is at most
$\sqrt{1-d^2/4}<\sqrt{287/288}$.

Inside the third span, orthonormalize the columns of $CA,CB$.
The overlap between the resulting isometries still has least
singular value greater than $1/500000$, since the original two-step
map factors through that overlap by contractions on both sides.
The orthogonal complements of their ranges in the third span are
exactly its sectors orthogonal to the respective tens. Orthogonal
complementation preserves the nontrivial principal angles, as seen
on the individual two-dimensional principal planes. Neither pair
has a right angle, since a vector in one sector perpendicular to
the other sector would lie in one original range and be perpendicular
to the other original range.

Write $C=VV^*$ in the third event basis. Cauchy–Binet for the
invertible full $A^*VV^*B$ selects ten columns of $V$ such that
both corresponding overlap minors are nonzero. Taking a perfect
matching for each minor gives the disjoint paths. A direct perfect
matching exists by the [two-ten lower cosine bound](TT_PRINCIPAL_BOTTOM.md).
The union is two-regular, and following one direct edge and one
path at a time gives cycles of length divisible by three. Triangle
freedom rules out length three.

Finally on the state complement
$\operatorname{tr}(T^*K)=-1$, since the full trace is zero by
disjoint support. Each common trine plane contributes $-1/8$,
the product of the three inner products of the lines around the
plane. Eight common planes would leave one line on each ten.
Both $T$ and $K$ would have nonzero entries between these last
lines by invertibility and reduction of the planes. The residual
trace could not vanish. This extends the two-ten part of
[Theorem 3.76](../../exclusions/13-pair-reduction.md) to arbitrary
third size. The assertion on rank one follows from Lemma 3.74 there.

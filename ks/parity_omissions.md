# Every class in an odd parity proof omits at least eight labels

**Theorem.** Let a family of projections on a finite-dimensional
complex Hilbert space have sum $4I$. Suppose there are $n$
resolutions of the identity in this family, called labels, and every
member appears in an odd number of labels. If $n$ is odd, every nonzero
member is absent from at least eight labels. Consequently there is
**no nontrivial proof with at most eleven labels**, and at thirteen
labels the only possible class sizes are **one, three and five**.

This argument is analytic and uses no restriction on the dimension or
the number of singleton labels.

## Weighted resolution and a class omitting six labels

In positive dimension there must be at least four labels, so $n\ge5$.
Let $P_A$ be the sum of the members whose label set is exactly $A$.
Every class is a projection. Distinct classes sharing a label are
orthogonal. Subtract the cover sum from the sum of all resolutions and
divide by two to obtain
$$
 \sum_A \frac{|A|-1}{2} P_A=\tfrac{n-4}2 I. \tag{1}
$$
Call the coefficients weights. Every nonzero class of positive weight
has a nonorthogonal positive-weight neighbour by compressing (1)
to that class, since its own weight is integral. Each such edge has a
positive-weight common neighbour by sandwiching (1) between the two
classes. Thus each lies on a triangle of disjoint label sets, each of
size at least three. A positive-weight class must exist by (1). Thus
$n\ge9$, and every positive-weight class omits at least six labels.

Suppose $P_F$ is nonzero with $|F|=n-6$. Let $J$ be the six labels
outside $F$, and choose a unit vector $u\in\operatorname{ran}P_F$.
For any split $p$ of $J$ into complementary triples $B_p,C_p$,
sandwiching (1) gives
$$
 P_{B_p}u=2P_{B_p}P_{C_p}u,\qquad
 P_{C_p}u=2P_{C_p}P_{B_p}u.
$$
Indeed $C_p$ is the only possible common neighbour of positive weight
for the first edge, and likewise for $B_p$ on the second.
Consequently
$$
 \|P_{B_p}u\|^2=\|P_{C_p}u\|^2=:w_p,\qquad
 \langle P_{B_p}u,P_{C_p}u\rangle=w_p/2 .
$$
No class of size five can be nonorthogonal to $P_F$, since the two would have no
positive-weight common neighbour. Thus (1) on $u$ gives
$$
 \sum_p (P_{B_p}u+P_{C_p}u)=\tfrac32u,\qquad
 \sum_p w_p=\tfrac34 .
$$

Retain the splits with $w_p>0$. Normalize the two outputs in each to
unit vectors $b_p,c_p$. Vectors from different splits are orthogonal,
since their triples intersect. Thus we have two orthonormal lists,
orthogonal to one another,
$$
 z_p=(b_p+c_p)/\sqrt3,\qquad y_p=b_p-c_p.
$$
Write $Z,Y$ for their spans, $v=(\sqrt{w_p})_p$, $W=\operatorname{diag}(w_p)$.
Then $u=\tfrac2{\sqrt3}\sum_p v_p z_p$. Let $\sigma_{jp}=1$ if
$j\in B_p$ and $-1$ otherwise, for $j\in J$.

## The classes carrying two of the six labels

In each active triple class separate out the line of $b_p$ or $c_p$.
The sum of these line projections acts by $3/2$ on $Z$ and $1/2$ on
$Y$. Call the other projections, including any remainders in these
classes, residual. A residual class carrying at least two labels of $J$
annihilates $u$. A class meeting $F$ is orthogonal to the root, while
a class contained in $J$ is a triple or quintuple. The quintuples are
orthogonal to the root and all the output of the triples at $u$ was
separated out.

For a residual class carrying $j\in J$, its range projects orthogonally
onto $Z\oplus Y$ inside the span of
$$
 d_{j,p}=\tfrac12(z_p-\sqrt3\sigma_{jp} y_p).
$$
In each split plane this is the line perpendicular to the selected
active triple line carrying $j$. For several labels, only columns
where their signs agree are available. For three or more labels at
most one such column exists. The projected range then vanishes by
orthogonality to $u$, since $\langle u,d_{j,p}\rangle=v_p/\sqrt3>0$.

For each pair $e=\{j,k\}\subset J$, let $R_e$ be the sum of all
classes carrying exactly $e$ in $J$. It is a projection, and
$R_eR_f=0$ for distinct intersecting pairs. Put $R=\sum_e R_e$.
Let $\Pi$ project onto $Z\oplus Y$ and write
$$
 C=(\Pi R\Pi)|_{Z\oplus Y}
   =\begin{pmatrix}X&N\\N^*&L\end{pmatrix}.
$$
We have $Xv=0$ by $Ru=0$. Also
$$
 L\succeq I. \tag{2}
$$
Indeed subtracting the cover sum from the six resolutions in $J$
gives $2I=\sum_A (|A\cap J|-1)P_A$. On compression to $Y$ the
selected triple lines contribute $I$, the classes carrying exactly
two labels contribute $L$, and all other contributions are zero or
negative.

## A sign identity and a quadratic bound

Let $g_{pp}=1$ and, for $p\ne q$, put
$g_{pq}=\tfrac12\sum_{j\in J}\sigma_{jp}\sigma_{jq}\in\{1,-1\}$.
Then
$$
 L_{pq}=3g_{pq}X_{pq}. \tag{3}
$$
To see this consider the contribution of $R_e$ with $e=\{j,k\}$.
On its available columns the $y$ coordinates equal the $z$ coordinates
times $-\sqrt3\sigma_{jp}$. Both $p$ and $q$ must be available to
contribute. For different splits the four sign patterns across the
two columns occur with counts $2,2,1,1$. The patterns of multiplicity
two have sign product $g_{pq}$, and only these can contain the pair
$e$. This proves (3), including the immediate diagonal case.

Let $D$ act by $3W$ on $Z$, $W$ on $Y$, and zero elsewhere.
For disjoint pairs $e,f$ we have $R_e D R_f=0$. Indeed on any column
available to both, the pairs occupy opposite triples, since four
labels cannot fit into one triple. Their corresponding $d$ directions
have zero inner product with the weight $\operatorname{diag}(3,1)$.
Intersecting distinct pairs are already orthogonal. Therefore
$$
 \operatorname{tr}(D R^2)=\operatorname{tr}(D R).
$$
Since $C^2\preceq(\Pi R^2\Pi)|_{Z\oplus Y}$, dropping positive terms
from the off-diagonal block and using (3) gives
$$
 12\operatorname{tr}(WX^2)
 =3\operatorname{tr}(WX^2)+\operatorname{tr}(WL^2)
 \le 3\operatorname{tr}(WX)+\operatorname{tr}(WL)
 =6\operatorname{tr}(WX). \tag{4}
$$
Here the diagonal of $L^2$ is nine times that of $X^2$ by (3).

Finally $M=W^{1/2}\sigma^*\sigma W^{1/2}$ is positive, with
$\operatorname{tr}M=6\operatorname{tr}W$. Expanding by entries using
(3), with diagonal sign inner products six and off-diagonal ones
$2g_{pq}$, yields
$$
 6\operatorname{tr}W\le\operatorname{tr}(ML)
 =12\operatorname{tr}(WX)+6v^*Xv=12\operatorname{tr}(WX).
$$
The inequality uses (2). Together with (4) this implies
$$
 \operatorname{tr}\bigl(W(X-I/2)^2\bigr)
 \le\tfrac14\operatorname{tr}W-\tfrac12\operatorname{tr}(WX)\le0.
$$
Since $W$ is positive definite, $X=I/2$. This contradicts $Xv=0$, proving the
eight-label omission bound since all omission counts are even.

If $n=9$ this leaves only singleton classes, contradicting (1).
If $n=11$ it leaves triples and singletons. The triples then sum to
$7I/2$ by (1), so the singletons sum to $I/2$. This is impossible in
positive dimension since a nonzero projection cannot be bounded by
$I/2$.
$\square$

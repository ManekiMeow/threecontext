# The five middle members must contain an orthogonal pair

**Theorem 37.1.** Under the hypotheses of [§36](middle-test.md)
at least **three** extra rays are needed on the outer lines. Thus
the second alternative of Theorem 36.1 is unnecessary. Some two
middle members are perpendicular.

We keep $L_i,M_i,R_i$ for heights and also use their labels for the
corresponding rays. The two outer directions $L_i,R_i$ are opposite,
and $M_i$ is a quarter-turn from $L_i$. Write $C_i=\cos d_i$ with
$d_i=a_i+a_{i+1}$. For each of the three types the horizontal inner
product with the next member of that type is positive, and with the
second next member is $-C_i$.

## Which signs are possible?

The two bases across spacing $i$ in cyclic projection order are

$$
U=(R_i,M_{i+2},L_{i-1}),\qquad
V=(L_{i+1},R_{i+2},M_{i-1}).
$$

Orient their unit rays towards $x$. The transition matrix has the form

$$
U^tV=\begin{pmatrix}
a&b&c\\
d&e&f\\
g&h&j
\end{pmatrix},
\qquad c,d,e,h,j>0.
$$

Indeed $c,d,h$ use consecutive positions in the angular order,
and $e,j$ have perpendicular horizontal projections. The sign of
$a$ is that of $D_i-1$ for the contact ratio of §36.

* If $a\le0$, then $g<0$ by the first-column argument of
  [Lemma 32.1](interlaced.md). The first and third rows now give
  $b<0$. The cofactor identity $f=bg-ah$ gives $f>0$.
* If $a>0$, at most one of $b,f,g$ can be nonnegative. Otherwise
  two nonnegative rows would have strictly positive inner product.

Thus a nonnegative inner product between any two $L$ members two
classes apart, or any two such $R$ members, requires a **positive**
spacing, meaning $D_i>1$. Only one of the three same-type pairs
in its transition matrix can then have nonnegative inner product.

## Suppose only two outer extras suffice

There are at least two by §36. With just two, both are needed in
the spacing tests of [§20](five-angles.md), one per missing contact.
Indeed a triple can supply the incoming and outgoing tests only
using two opposite rays. No extra pole outside the original frames
needs to be active, as in §36.

By [§35](five-triples.md) the two missing contacts have ratios
$D>1$ and $1/D$. Each test replaces just one of its endpoints by
an extra perpendicular to the other. Thus one extra has its original
height divided by $D$, and the other has its original height
multiplied by $D$. Call them the lower and higher replacements,
respectively.

Consider selecting $x=0$ and **all five $L$ rays**. In each frame
choose the pole along the outer line and take the $L$ direction in
every active pair. Also test the five $R$ rays with their corresponding
direction. These choices meet every obligation, since each survivor
contains one member of each type. Conflicts are possible only between
directions two classes apart.

The replacements cannot conflict with one another in either selection.
They are either opposite mates, or each is the mate of an original
ray of the unselected type. In the latter case at distance two their
product exceeds one, since

$$
L_i^2 L_{i+2}^2=\frac{X_i X_{i+2}Y_i}{Y_{i+1}}<Y_i^2,\qquad
R_i^2 R_{i+2}^2=\frac{X_{i-1}X_{i+1}Y_i}{Y_{i-1}}<Y_i^2
$$

by the height formulas and monotonicity of sine.

The lower replacement cannot block either selection. For example, if
it points as $R_i$, it already contacts $L_{i+1}$, excluding contact
with $R_{i+2}$ in that same basis. Contact with $R_{i-2}$ would give
$R_i R_{i-2}>C_{i-2}$, requiring a second positive spacing. The $L$
case is the reflection of this argument.

The higher replacement can block just its own type. So the other
selection must fail by direct orthogonality across the sole positive
spacing. Both cannot fail that way, by the sign test above.

## The ratios around the circle

Rotate and reflect so that $D_0=D$ and the higher replacement points
as $R_n$, where $D_n=1/D$ and $1\le n\le4$. The direct orthogonality
is then on the $L$ side. For the higher replacement the contact with
$L_{n+1}$ excludes contact with $R_{n+2}$ as before. We have proved

$$
L_4 L_1=C_4,\qquad D R_{n-2}R_n=C_{n-2}.
$$

Write $Q_i=R_i/L_i$, $K_i=R_i L_i$. Since $D_i=Q_i/Q_{i+1}$
and $\prod_i Q_i=1$ by §35, this gives

$$
Q_i=D^{(n-5)/5}\quad(1\le i\le n),\qquad
Q_i=D^{n/5}\quad\text{otherwise}.
$$

If $n=1$, dividing the two contact equations requires
$Q_4 Q_1=D^{-1}$, whereas the formula gives $D^{-3/5}$.
If $n=3$, then $Q_4Q_1=D^{1/5}>1$, so $R_4R_1>C_4$.
This would require $D_4>1$, again impossible.

For $n=2,4$ the extras cannot be mates of each other. Indeed the
higher one is on class $n$, the lower on class 0 or 1. Thus both
are survivor mates and the last table of §36 gives
$K_n=1/D$ and either $K_0=D$ or $K_1=D$.

* At $n=2$, $K_1=D$ would give
  $1=K_1K_2=D_1X_1^2=X_1^2$. Hence $K_0=D$. But
  $(D R_0 R_2)^2=D^2K_0K_2Q_0Q_2=D^{9/5}>1$.
* At $n=4$, $K_0=D$ would give
  $1=K_4K_0=D_4X_4^2<1$. Hence $K_1=D$. But
  $(L_4 L_1)^2=K_4 K_1/(Q_4Q_1)=D^{2/5}>1$.

Both contradict the contact equations. This rules out two outer
extras and proves Theorem 37.1.

## Remaining equations

With at most one place outside the fifteen survivors, ten poles,
$x$ and three outer extras, there is no pair of two extra rays
on a middle line. So the $M$ selection requires $f=0$ in at least
one transition matrix. This forces $D_i>1$ there and precludes
both same-type outer contacts in that matrix. The two outer
selections must still fail elsewhere or through replacements.
The budget for all outer extras is now **three or four**.

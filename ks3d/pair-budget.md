# The product over all replaced endpoints

Assume [§40](opposite-contact.md). Use the choices of offending edges
in the spacing tests of §38, now marking **every** extra endpoint of
these edges, including second replacements at positive spacings.

**Proposition 41.1.** At most two classes have $K_i\ge1$. If there
are two, they are adjacent. If all $K_i\le1$, then $P\le2$ and
$g\le3$. Four marked rays then require two classes with $K_i=1$
and a double replacement at their common spacing.

Indeed the two strict same-type product bounds in [§37](outer-tests.md)
give $K_iK_{i+2}<Y_i^2<1$. This proves the first assertion. If all
$K_i\le1$, every positive spacing needs a lower replacement belonging
to a pair of two extras, with its mate higher. Hence $P\le2$.

For each marked extra divide the original height by the new one.
The product of these quotients is $\prod D_i=1$, since a double
replacement contributes the product of its two quotients at that
spacing. Each marked ray occurs just once. If all four extras are
marked, each is on an outer line. Each pair of two extras on line $i$
contributes $K_i$, as does each individual mate of a survivor.
Thus if $K_i\le1$ throughout, all marked rays are on classes with
$K_i=1$. In these classes survivor mates are already survivors, so
both extra pairs must be pairs of two extras. But marking all four
would use both oriented directions on each of two distinct classes,
since a spacing uses at most one replacement per endpoint. The
classes are adjacent, so their common spacing requires both
replacements. Thus even with four marked rays at most three
spacings are missing.

In fact, if the classes are 0 and 1, both outer pairs are already
perpendicular and $D_0=1/X_0^2>1$. The remaining two marked
directions pay at spacings 4 and 1.

## Two opposite contacts

**Proposition 41.2.** If $K_0=K_1=1$, then $P=2,N=B=1$. With four
marked rays the missing spacings are $4,0,1$. With three marked
rays, up to reflection, the positive spacing other than 0 and the
negative spacing are 1 and 2 in some order. In this second case

$$
K_2=X_0^2,\qquad X_0 X_3=X_1 X_2 X_4,\qquad X_4<X_1.
$$

First $D_0=1/X_0^2$ and the middle pair at this spacing satisfies

$$
M_2M_4=\frac{Y_4Y_0}{D_0 X_0}=X_0 Y_4Y_0<C_2.
$$

Thus the middle contact of §37 must occur at another positive
spacing. This gives $P=2,B=1$ and two pairs of extras, each with
one lower ray. If all four extras are marked, the preceding argument
requires the two pairs on classes 0 and 1 and a double replacement
at 0. One other spacing must be positive and one negative. Reflect
so the lower ray on class 0 pays at 0 and the lower ray on class 1
pays at 1. These other spacings then have
$D_4=K_4/X_4^2<1$ and $D_1=K_2/X_1^2>1$.

With three marked rays, each missing spacing uses a single replacement.
The negative replacement is the mate of one of the two lower rays.
On their common class $k$, multiplying their quotients gives
$K_k=D_{k-1}D_k$, the reciprocal of the other positive ratio. Hence
$K_k<1$ and $k$ is neither 0 nor 1. Their spacings therefore avoid
0, so $K_k=X_0^2$. Up to reflection $k=2$ or $3$.

We have $\prod K_i=\prod X_i$ and
$Y_2^2=X_0^2 X_1 X_4 Y_4 Y_0$ by the formula for $D_0$ in §35.
If $k=3$, then $D_1=D_4=1$, giving $K_2=X_1^2,K_4=X_4^2$.
The product now requires $X_2 X_3=X_0 X_1 X_4$, impossible since
$X_2X_3<Y_2^2<X_0 X_1 X_4$. Thus $k=2$ and $D_3=D_4=1$, giving
$K_4=X_4^2$ and $K_3K_4=X_3^2$. The product gives
$X_0 X_3=X_1 X_2 X_4$, and $X_0^2 X_4^2=K_2K_4<Y_2^2$ gives
$X_4<X_1$.

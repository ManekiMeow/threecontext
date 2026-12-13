# Distance-seven equations and uniqueness of the opposite contact

**Theorem 42.1.** In the real five-triple repeated order of
[§40](opposite-contact.md), at most 30 rays, there is exactly one
class with $K_i\ge1$. Its two opposite members are perpendicular.

## Which class supplies a distance-seven contact?

Keep the heights and gaps of [§35](five-triples.md), and put
$T_i=\cos a_i$. The non-neighbouring basis pair containing $L_i$
and $R_i$ has three pairs at distance seven. Divide their height
products by the positive quantities needed for perpendicularity.
The three ratios are

$$
\begin{array}{c|c}
\text{pair}&\text{ratio}\\\hline
L_i,R_i&K_i\\
R_{i+1},M_{i+2}&s_i=X_iY_i/(K_iT_{i+1})\\
L_{i-1},M_{i-2}&t_i=X_{i-1}Y_{i-2}/(K_iT_{i-2})
\end{array}
$$

Indeed $L_i R_{i+1}=X_i$ and $R_i M_{i+2}=Y_i$ within the two
bases, and reflection gives the last row. An entry of one gives
a contact, an entry above one gives a strictly positive inner
product. At most one of the three can be at least one by Lemma 33.2.
Also

$$
X_i^2 < X_i Y_i/T_{i+1} < Y_i^2
$$

since $Y_iT_{i+1}-X_i=\cos(a_i+a_{i+1})\sin a_{i+1}>0$.
The reflected inequalities hold for $t_i$.

In particular if $K_i\ge1$ and $D_i\le1$, then
$K_{i+1}=D_i X_i^2/K_i\le X_i^2$. Hence $t_{i+1}>1$.
This removes **all** distance-seven contacts from class $i+1$.
Likewise $D_{i-1}\le1$ removes all of class $i-1$ via $s_{i-1}>1$.
Here a contact from a class means one from its row group in the
table, even if its two rays belong to other classes.

## One perpendicular and one strictly positive opposite pair

By §§40–41 the only possibility with $h>0$ is, up to symmetry,
$K_0=1$ and $K_1>1$. Then $N=B=1$, $J=0$, and
$5\le A\le5+e-h=5$ by §40. Thus classes 2, 3 and 4 must each
supply a contact. Consequently $D_4,D_1>1$ by the preceding test.
Also $D_0=K_1/X_0^2>1$.

All four places are now needed for single replacements at four
distinct spacings. At 4 the lower replacement is on class 4 or 0.
Its mate is an extra, higher than the corresponding survivor since
both classes have $K_i\le1$. At 0 the lower replacement also needs
a higher extra mate. Indeed $D_0$ exceeds **both** $K_0,K_1$, so
the replacement's height times that of the opposite original member
is strictly below one. These two lower replacements cannot be mates
and their two higher mates would both have to pay at the sole
negative spacing. This is impossible.

## Two perpendicular opposite pairs

Take $K_0=K_1=1$ and the indexing of [§41](pair-budget.md).
Here $D_4\le1$ in both remaining cases, so $s_4>1$ and $t_4<1$.

**Three marked extras.** Class 4 supplies no contact, and
$K_2=X_0^2>Y_2^2$ by $Y_2^2=X_0^2 X_1 X_4 Y_4 Y_0$. Thus $s_2<1$
and a possible $t_2=1$ would cover $L_1$, already covered by its
opposite. Class 3 supplies at most one target. In total at most
five distinct outer targets are covered at distance seven.

At distance six the only positive spacing without a middle contact
is 0. Its two candidate outer pairs are $R_0,R_2$ and $L_4,L_1$.
By §37 at most one pair can contribute via originals or lower
replacements, and either pair has one target already covered.
The single negative charge adds at most one target and the remaining
extra at most two by §38. This gives at most $5+1+1+2=9$ of ten.

**Four marked extras.** The other positive spacing is 1, so the sole
middle contact is $M_3,M_0$. Apply the quadrant test with target
$M_2$ at index 13. Its window consists of $M_0,R_1,L_3,M_4$.
Neither middle member contacts the target. The other two fail since
$s_0,t_4<1$. The extra pairs are on outer lines 0 and 1, and the
line of class 0 is disabled by the middle choice there. The extra
pointing as $R_1$ is lower since it pays at 1, so cannot contact
$M_2$ either. This is a valid selection, a contradiction.

These exclusions and Theorem 40.1 give the assertion. They still
allow a single opposite contact with all other $K_i<1$.

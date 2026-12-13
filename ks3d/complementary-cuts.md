# Two additional perpendicular lines in the large interval

Assume $E=8$. By [§86](two-free-cuts.md) there is a split
pair using $M_j$. As usual write $d=d_j$, $A=\tan d$,
$w=\sec d$, $t=(1+w)/2$ and $T=T_J$.

**Lemma 87.1.** Another split belongs to one of the two copies
of the $j$ interval.

Otherwise $T\le t/\sin^2 d$ by bounding the contributions
from all other intervals by the squared secants. The inequality
is strict since the other four angles are positive. Consequently
$$
 w\le T<\frac{w^2}{2(w-1)},\qquad
 1\le T H_{M_j}^2<\frac{w^2}4 .
$$
The first forces $w<2$, the second $w>2$.

**Proposition 87.2.** The other two pairs cannot be free
pairs on two perpendicular lines inside the $j$ copies,
at a residue different from $M_j$. This applies even if only
one of these two pairs belongs to $J$.

## The untranslated split

Suppose they are. All eight places are spent. The untranslated
split must belong to $J$, since [§78](five-short-bases.md)
requires splits in two different copies. Use the all-middle
choice of §82. The pole of the original split stays at zero
and $M_j$ meets its pair. We may decide which of the two
new pairs to activate. Thus both members of each new pair
must contact middle choices. One member on each line must
contact some $M_i$ with $i\ne j$, since only one member
could contact $M_j$.

Measure the common cut from its **nearer** boundary by $s$.
Put
$$
 u=\tan s,\quad U=Au,\qquad F=(1+U)/(1+u^2).
$$
For either line, contact with $M_i$ for $i\ne j$ requires
projected magnitude at least $\sin(s+\theta)$ for one of
$\theta=a_i,b_i$. Indeed modulo a quarter-turn use the arc
between the two residues whose sine gives the magnitude.
The actual part of the $j$ interval is at least $s$.
With $B_i=\cot d_i>A$, the calculation of §81 gives
$$
 \frac{\sin^2(s+\theta)}{H_{M_i}^2}
 \ge\frac{4B_i u(1+B_i u)}{1+u^2}>4UF .
$$
Using just the untranslated pair in $J$ gives
$4UF<T\le wF$. Hence $U<w/4$ and $T<w(1+w/4)$.
Since $1\le T H_{M_j}^2\le T(w-1)/2$, we have $w>7/4$.

## Pinning the middle choice

Fix $M_j$ and remove the pair $L_j,R_j$. There is no
interior cut outside the $j$ copies, so the factors
$\cos^2 d_i$ for the other four intervals exactly cancel
their denominators after inserting the boundaries.
Keeping the untranslated interval alone gives a ratio in
§81 of at most $F/w<1$ throughout. The forced
choice bound now gives $H_{M_j}^2\le F/w$.

The two end heights in §77 have ratio at most $T/w\le F$,
so $\sin a_j,\sin b_j$ also have ratio at most $F$.
The larger is at least $\sin(d/2)$. Therefore
$$
 (w-1)/(2F)\le H_{M_j}^2\le F/w.
$$
In particular $w(w-1)<2(1+w/4)^2$ and $w<7/2$.

## If only one new pair belongs to the component

Then $4UF<T\le tF$ and $T\le t^2$. Hence $U<t/4$
and $t>7/5$ as in §83. Also $t<9/4$. But
$$
 F<\frac{1+t/4}{1+t^2/(16A^2)}\le w/t .
$$
For the strict step the fraction $(1+U)/(1+U^2/A^2)$
increases up to $U=w-1$, which exceeds $t/4$. The second
step reduces to $16(t-1)(t-2)^2\le wt$.
The left side is at most $16(2/5)(3/5)^2$ on $[7/5,2]$
by differentiation and at most $5/4$ on $[2,9/4]$.
Both are below $(9/5)(7/5)$. This contradicts $w\le T$.

## If both new pairs belong to the component

The two non-$j$ contacts must use **different** middle members.
Otherwise their squared horizontal products sum to one by
perpendicularity of the two lines. But for $p=\sin d>4/5$
we have
$$
 2T H_{M_i}^2\le T(1/p-1)
 <\frac{1+w/4}{wp(1+p)}<1 .
$$
For the smaller of the two angles $d_i$ we thus have
$B_i\ge\cot((\pi/2-d)/2)=w+A>2A$.

The middle copy has three pieces, so with $G=\cos^3(d/3)$
the contribution of its numerator is at most $G$ by
concavity of log cosine. We have
$$
 w\le T\le wFG,\qquad G\le (2+1/w)/3 .
$$
The latter follows from the triple angle identity and
$1-\cos(d/3)\ge(1-\cos d)/9$. Thus
$U\ge U_0=1/G-1\ge(w-1)/(2w+1)$.
The contact inequality and $B_i>2A$ require
$$
 \frac{8U(1+2U)}{1+U}<wG .
$$
The left side increases, hence $8U_0(1+2U_0)<w$.
This contradicts
$$
 8(w-1)(4w-1)-w(2w+1)^2>0
 \qquad (7/4<w<7/2).
$$
Indeed with $z=w-7/4$ the polynomial is
$(9+324z+112z^2-64z^3)/16$ and $z<7/4$.

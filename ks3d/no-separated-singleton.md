# A separated singleton is impossible at zero z

**Theorem 63.1.** In [§61](four-triple-cuts.md) only the row
with **three consecutive singleton slots** can occur.

Work with the other row and the notation of
[§62](separated-singleton.md), in slots. Write $s=G+A+B$,
so $s+C+D+E+F=\pi/2$. We use $S_j$ to denote the statement
that the original pair in slots $j,j+2$ has nonnegative inner
product. At most one $S_j$ in each residue modulo five holds.

## A general exclusion at a singleton

**Lemma 63.2.** In any repeated order of §51, two consecutive
nonpositive short products at slots $j,j+1$ imply that $S_j$
is false.

Indeed
$$
 H_jH_{j+2}
 \le \frac{X_jX_{j+1}}{H_{j+1}^2}
 =\frac{X_jX_{j+1} F_{j+6}}{F_{j-4}F_{j+1}}
 < F_{j+6}<\cos(a_j+a_{j+1}).
$$
The two denominator factors each include the corresponding gap
and another positive gap. The last comparison uses the complement
of the two gaps, which strictly contains the five-gap sum.

In our row this rules out $S_{14}, S_0, S_7$.

## A perpendicular opposite pair on the first or last triple

By §62 all opposite products are nonpositive. Suppose first that
$K_4=1$, so $S_2$ holds. The reflection of $K_7K_{14}<1$ gives
$K_{11}<1$. Thus $S_9$ is false, as is $S_{12}$ by $S_2$.
Neither 9 nor 14 is covered by a nonnegative long pair, since
their remaining possibilities were $S_7$ and $S_{14}$.

Both positions have residue 4, so the two spares of §62 are
necessarily separate mates of survivors. No such mate can
cover 12, by the last paragraph of §62. Thus $S_{10}$ is
necessary, excluding $S_5$. With $S_7$ false as well, position
7 needs a spare. To cover $7,9,14$, one spare must cover both
residues 2 and 4 including 7. By §62 this is the mate of 3,
which contacts 7 and 14.

The angles from 3 to 7 and from 14 to 3 are $C$ and $s$,
respectively, since these are steps of four **slots**. Thus
$$
 H_7=H_3\cos C,\qquad H_{14}=H_3\cos s.
$$
Using $H_2H_7=\sin C$, $H_4H_{14}=\sin s$ and $H_2H_4=1$
gives $H_2H_3=\tan C$ and $H_3/H_2=\tan s$. But the actual
gap formulas give
$$
 H_2^2=\frac{[C]\sin s}{[DEF]},\qquad
 \frac{H_3^2}{H_2^2}=\frac{[CD][DEF]}{[EF][C]}>1 .
$$
So $\tan s>1$. On the other hand $H_2^2<H_2H_3=\tan C$
implies
$$
 \cos C\sin s < [DEF]=\cos(s+C)<\cos C\cos s ,
$$
a contradiction. Reflection also excludes $K_{14}=1$.

## Two forced coplanar triples

Now none of $S_2,S_7,S_{12}$ holds. Between residues 2 and 4
there is no nonnegative long pair. Each residue has only one
other non-neighbouring basis, so at least two positions in each
residue need spares. As in §62 the only way to cover four such
positions is by the mates of **both** 3 and 13. Hence
$$
 H_7=H_3\cos C,\quad H_{14}=H_3\cos s,\quad
 H_9=H_{13}\cos F,\quad H_2=H_{13}\cos s.
$$
Since $H_3H_{13}=\sin s$, $H_2H_7=\sin C$ and $H_9H_{14}=\sin F$,
we have
$$
 \tan C=\tan F=\sin s\cos s,\qquad C=F .
$$
On multiplying the heights of 2 and 14 the gap formulas give
$$
 \sin s\cos^2s=H_2H_{14}=\frac{\sin s\sin C}{\cos(s+C)} .
$$
Substituting the tangent equality yields $\cos^4s=\sin s$.

The two sides are strictly decreasing and increasing respectively
on this interval. Comparison at $\pi/6$ and $\pi/4$ therefore
gives $\pi/6<s<\pi/4$. Thus
$\tan C>\sqrt3/4>\sqrt2-1$ and $C>\pi/8$. In particular
$D+E=\pi/2-s-2C<\pi/12$.

But the nonpositive short product at 7 requires
$$
 \sin D\ge H_7H_8=
 \frac{\sqrt{[DEF][C][EF][CD]}}{\sin s}
 >\sin^2 C>\sin^2(\pi/8)>\sin(\pi/24).
$$
The last inequality follows for instance from
$\sin(\pi/24)<\pi/24< (2-\sqrt2)/4$.
By reflection $E>\pi/24$ as well. This contradicts the sum
bound and proves the theorem.

In particular **if $h=0$**, §§59–60 and this theorem leave
only the 30-ray case with four consecutive triples and three
consecutive singletons. The argument here also excludes the
separated singleton when $h>0$ and $z=0$.

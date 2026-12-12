# Reducing the four-basis case to two curves

Work over the reals. Fix $x$ with $h_x=4$ and use the 19-ray core of
[Theorem 12.1](rooted-bases.md). The four pole-free bases are $F^s$, $s\in\mathbb Z/4$.
Write $q_i^s$ for their members, with $i$ fixed along a quarter-turn orbit.
Orient a nonhorizontal ray towards $x$ and write it as $r+u x$ with $r$ a horizontal
unit vector and $u>0$ its **height**. The squared overlap with $x$ is $u^2/(1+u^2)$.

The three groups have heights $H_i$. Their three angles modulo a quarter-turn have
positive cyclic gaps $a_{12},a_{23},a_{31}$ summing to $\pi/2$, and

$$
H_i H_j=\sin a_{ij}.
$$

In particular $H_i\le1$ in a KS set by the threshold colouring of §12. In this note
we assume that **no height is 1 and no gap is $\pi/4$**.

**Proposition 14.1.** If the only bases through $x$ are the three mandatory ones,
the set needs at least 31 rays. The same holds if, in every additional basis
through $x$, at least one of the two other members lies in no further basis.

The proof counts incidences of actual rays instead of common normals that could be
added. The remaining case has just one additional pair of poles that can affect
the tests.

## What can block a test?

Use the twelve tests of [§13](four-bases.md). To test group $i$, first put one of
its copies at angle zero. Label the next and previous groups $j,k$ modulo $\pi/2$.
Use any generic quadrant containing

$$
-a_{ik},\quad 0,\quad a_{ij}.
$$

Select the rays in this quadrant as in §12, leave $x$ at zero, and add the copy of
$i$ at angle $\pi$ to meet the missed basis. The assumptions on heights and gaps make
the four chosen core rays compatible. Remove the added ray's mate in its plane
through $x$ if present. Repeat by rotating the quadrant together with the test by
each quarter-turn. A KS set must stop **all twelve** attempts.

Rays in no triangle may always be given zero. Every extra nonhorizontal ray lies
in a pair at a pole, since all four pole-free bases are specified. Its partner has
the opposite horizontal direction and reciprocal height. This pairing is unique,
as a nonhorizontal ray has at most one pole neighbour. The partner may itself be
a core ray.

A pole outside the original six has no perpendicular contacts to the twelve core
rays. We can select it and set both alternatives in each of its pairs to zero.
This only relaxes the test, provided its perpendicular pole is unselected, if
present. Thus we can ignore all additional poles except perpendicular pairs
**both** of whose members have alternatives. Each such pair costs at least six rays
including the poles, so through order 30 there can be at most one. Under the
hypothesis of Proposition 14.1 there are none.

For a fixed oriented horizontal direction, just one rotation of each group's test
can select a ray there. To stop the test the ray must be perpendicular to the added
copy. If the angle from its projection to the direction at the centre of the test
(the copy opposite the added one) is $\delta$, the required height is
$\cos\delta/H_i$. Reversing the direction gives the same height and the opposite
test. In particular a pair can stop both tests of a group on that line only at
height 1.

## Cost at the six original poles

On either horizontal line of group $i$, an extra ray cannot stop a test of $i$.
Its only possible contact would be as the mate removed in the test. The two
heights required to stop groups $j,k$ respectively are

$$
T_{ij}=\frac{\cos a_{ij}}{H_j}=H_i\cot a_{ij},\qquad
T_{ik}=\frac{\cos a_{ik}}{H_k}=H_i\cot a_{ik}.
$$

Their product is strictly greater than 1, since

$$
T_{ij}T_{ik}=\frac{\cos a_{ij}\cos a_{ik}}{\cos(a_{ij}+a_{ik})}>1.
$$

If different, each ray stops at most one test. If equal, both exceed 1, so a ray
stopping two tests has a mate stopping none. This still costs two extra rays unless
the mate is a core ray. The only possible saving requires

$$
a_{ij}=a_{ik}=a,\qquad H_i\cot a=1/H_i.
$$

Now $H_i^2=\sin^2 a/\cos(2a)=\tan a$, equivalently $\tan(2a)=2$.
In particular $a\in(\pi/6,\pi/4)$, the remaining gap $b=\pi/2-2a$ is smaller,
and only group $i$ has equal adjacent gaps.

## The exceptional cost is paid back

In this one shape put weight 2 on each test of $i$ and $1/2$ on each test of
$j,k$. The total is still 12. Write $H=H_i$ and $M=H_j=H_k$.
With $t=\tan a=(\sqrt5-1)/2$ we have

$$
H^2=t,\qquad M=H\cos a,\qquad \cos^2 a=1/(1+t^2)>t .
$$

On a line of $j$ or $k$, the height needed to block $i$ is $\cos a/H>1$.
It is smaller than $1/M$ and so needs an extra mate. That mate cannot stop another
test, by the product inequality and because the two required heights are different.
This pays for weight 2. On the lines of $i$, even both lighter tests together cost
only weight 1. Thus the original poles still require at least one extra ray per
unit of weight.

With weight 1 everywhere for all other shapes, the same cost conclusion holds
without exception. This proves Proposition 14.1, since $19+12=31$.

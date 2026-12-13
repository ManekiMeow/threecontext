# Two product obstructions at distance four

Use the repeated order and the slots, gaps $a_i$, heights $H_i$
and five-gap sines $F_i$ of [§51](no-seven-matching.md). Put
$X_i=\sin a_i$. A spacing with nonpositive inner product in space
necessarily has $a_i>0$ and

$$
H_i H_{i+1}\le X_i,\qquad H_i^2=F_{i-5}F_i/F_{i+5}.
$$

## The five nonpositive pairs must intersect

**Proposition 57.1.** Suppose $z=0$ and not all classes are triples.
At least two of the five nonpositive pairs share an endpoint.
Thus some singleton is bordered by two nonpositive spacings.

Suppose instead that the pairs are disjoint. Their five starts
have distinct residues by §32. In order of increasing residues,
jumps are $6$ or $-4$ since a jump of one would share a slot.
Closure forces zero or three jumps of $-4$.

As in §51 regroup the ten endpoint heights by basis. Pair each
factor $F_j$ with a start $i$ in $j,\ldots,j+4$, so $F_j\ge X_i$.
For all jumps of six translate the starts to the multiples of
three. The endpoints then have residues 0 and 1 modulo three.
The $F$ indices are the slots $j\equiv1\pmod 3$, since $j+5$
has residue 0. Use $i=j+2$ modulo 15. Otherwise
the two jumps of six are consecutive or have a single intervening
jump on the shorter side. In both cases the requested matching is
given in column order below.

| starts in traversal order | $j$ for $F_j$ | $i$ for $X_i$ |
|---|---|---|
| $0,6,12,8,4$ | $0,1,7,8,4$ | $0,4,8,12,6$ |
| $0,6,2,8,4$ | $0,1,2,3,4$ | $0,2,4,6,8$ |

The product of the five inequalities must be equality by the
assumed nonpositive signs. This is impossible in either row,
since the interval starting at 0 contains two positive gaps.
For the multiples of three it would leave all gaps outside the
five starts zero, giving five triple classes. This proves the
claim. A shared endpoint of two positive angular spacings is a
singleton by the step-four order.

## A singleton between two triples

**Proposition 57.2.** Suppose slots $5,6,7$ and $9,10,11$ are
two triple classes. At least one spacing starting at $11,0,4$
has **strictly positive** inner product in space. The assertion
rotates with the indices. If all three angular gaps are positive,
at least one therefore needs a replacement.

Indeed $a_5=a_6=a_9=a_{10}=0$. If the three products were
nonpositive, write $D_i=H_i H_{i+1}/X_i$ there. Multiplication
and cancellation give

$$
(D_{11}D_0D_4)^2=
\frac{F_{11}^2 F_0^2 F_{12} F_{14} F_7 F_4}
{F_9 F_2 X_{11}^2 X_0^2 X_4^2}>1.
$$

In fact $F_{11}>F_9$ and $F_0>F_2$ by the zero gaps and
$a_0>0$. The other factor of $F_{11}$ and $F_7$ both dominate
$X_{11}$, the other $F_0$ and $F_4$ dominate $X_4$, and
$F_{12},F_{14}$ dominate $X_0$. This proves the strict inequality
and the contradiction. Both propositions use only the real
projection geometry and signs.

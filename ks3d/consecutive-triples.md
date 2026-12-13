# The two ends of three consecutive triples

Work in the repeated order with projection classes of size at
most three, in the slot notation of [§51](no-seven-matching.md).

**Lemma 70.1.** If three consecutive classes are triples, the
product of the two opposite height products in the first and
third triples is strictly below one. This does not require a
ray cutoff or any information on the signs at the spacings.

Translate the triples to slots $0,\ldots,8$. Write $K_j=H_j H_{j+2}$
for a triple starting at $j$. Using $H_j^2=F_{j-5}F_j/F_{j+5}$
and $F_1=F_2=\sin(a_2+a_5)$ gives

$$
 (K_0K_6)^2
 =F_1^2 F_{10}F_8
 \frac{F_0}{F_{13}}
 \frac{F_3}{F_5}
 \frac{F_{12}}{F_{11}}
 \frac{F_6}{F_7}<1.
$$

Indeed $F_0=\sin a_2$ and $F_3=\sin a_5$, and the denominators
of the first two ratios include the same gaps. In the third
ratio $a_1=0$, and in the last $a_6=0$, so both are at most
one too. The factors outside the ratios are strictly below one.

## Paying for the coplanar windows

**Corollary 70.2.** Under [§59](only-frames.md), let $f$ count
unmarked extra mates of survivors that block three targets each
in the fifteen tests. The targets need not be outside the set
$D$ of [§48](coplanar-windows.md). With $L=10-2h-|D|$,
$$
 f\le L.
$$

Only the three contacts are used in the coplanarity proof of
§48. If a basis label has no nonnegative long pair then $L\ge f$
already by that proof. If none is missing, the only case left
for $f>L$ by [§50](tight-signs.md) is $f=2,L=1$ with both exterior
edges of the four-edge list strictly positive opposite pairs.

In **angular** indices normalize this list to $10,3,11,4,12$,
with the first window $13,14,0,1$. The first exterior pair
forces the triple $10,14,3$, so 14 cannot be the incoming
member whose mate gives this window. It must be the outgoing
member 0, in the triple $7,11,0$. The last exterior pair forces
$4,8,12$. In **slots** these triples start at $10,13,1$.
They are consecutive and the two end products exceed one,
contrary to the lemma.

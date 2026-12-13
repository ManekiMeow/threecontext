# Two possible arrangements of four triples at zero z

Use slots in steps of four as in [§51](no-seven-matching.md), with
angles $a_i$ and five-gap sines $F_i$. Use $X_i=\sin a_i$ and
$D_i=H_iH_{i+1}/X_i$ whenever the spacing is positive. A nonpositive
inner product of the two rays means $D_i\le1$.

## Two short pairs four slots apart

**Lemma 61.1.** In the repeated order with classes of size at most
three, $D_0,D_4\le1$ imply
$$
 a_9+a_{10}>a_0+a_1+a_2+a_3+a_4.
$$
In particular a triple in slots $9,10,11$ rules this out, strengthening
Proposition 57.2. The lemma rotates and has no ray cutoff.

Indeed the squared heights in §57 give
$$
(D_0D_4)^2=
\frac{F_0^2 F_1 F_{14}}{X_0^2 X_4^2}
\frac{F_4}{F_6}\frac{F_{11}}{F_9}.
$$
Suppose $a_9+a_{10}$ is at most the five-gap sum on the right
of the claimed angle inequality. Then
$$
\frac{F_4}{F_6}\ge\frac{X_4}{F_0},\qquad
\frac{F_{11}}{F_9}\ge\frac{X_0}{F_0}.
$$
For the first comparison cancel the common angle $a_6+a_7+a_8$
from the two sine arguments if the ratio is below one. This
can only decrease the ratio since $\sin(u+s)/\sin(v+s)$ is
increasing in $s$ for $0<u<v$ in this range. The numerator
angle left is $a_4+a_5$, and the denominator angle is
$a_9+a_{10}$. The second comparison uses the common angle
$a_{11}+a_{12}+a_{13}$ and leaves $a_{14}+a_0$ upstairs.
Now $F_1>X_4$ and $F_{14}>X_0$ since no three successive gaps
vanish. Hence the product is strictly above one.

## Placement of the charges

**Theorem 61.2.** Under [§59](only-frames.md) suppose $t=4,z=0$,
with either sign allowed on opposite pairs. Up to rotation and
reflection the only possible singleton slots and charged spacings
are as follows. Spacings are indexed by their starting slots.

| singleton slots | charged | nonpositive |
|---|---|---|
| $0,1,2$ | $5,11$ | $0,1,2,8,14$ |
| $0,1,8$ | $4,11$ | $0,1,7,8,14$ |

In both cases the charges join **two disjoint pairs of triples**.
Every spacing between singletons is an original contact since
neither endpoint has a pole. This uses the spacing test of
[§46](repeated-budget.md) with just the poles of §59.

To prove the list, the numbers of triples between consecutive
singletons sum to four. Rotation and reflection realize any
permutation of these three numbers.

* For $4,0,0$ the positive angular gaps start at $0,1,2,5,8,11,14$.
  Since 0 and 1 are original contacts, the five distinct residues
  required at nonpositive spacings force the first row.
* For $3,1,0$ take singletons $0,1,5$. The starts are
  $0,1,4,5,8,11,14$, missing residue 2.
* For $2,2,0$ take singletons $0,1,8$. Apply Lemma 61.1 to
  the triple at $9,10,11$ and the original contact at 0.
  This forces a charge at 4. Reflection about the centre of
  the spacing at 0 forces the charge at 11.
* For $2,1,1$ take singletons $0,4,8$. The starts are
  $0,3,4,7,8,11,14$. Both 7 and 11 must be nonpositive as
  their residues occur only once. The triple $1,2,3$ contradicts
  Lemma 61.1 translated by seven slots.

The two rows are necessary conditions. The proof uses neither
contact equations for the charged replacements nor the fifteen
opposite-quadrant tests after §59.

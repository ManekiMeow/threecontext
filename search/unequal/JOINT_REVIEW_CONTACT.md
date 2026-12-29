# Covariance of the projected neighbor sums against the marked partner

[Optional matrices](review_joint_contact.py) · [Independent check](review_joint_contact_control.py)

This uses the [centered pair columns](JOINT_REVIEW_CENTERED.md)
and a common label for both sides of a bipartite graph. It retains
a projection onto the third context and both defects.
For example, after fixing degree classes in $A,B$, we can test the
correlation of the defect at $k\in B$ with the sum of defects of
its neighbors in the specified class of $A$.
The test works for real or complex positive events in arbitrary
dimension and any triangle-free extension.

## Vector construction

Fix the physical order $A,B,C$ of sizes $a,b,c$.
For each $i\in A\cup B$ use two columns

$$
Y_i=((C-J)f_i,\ S f_i),\quad
S=2(A+B+C)-3I-3J,\quad J=\psi\psi^*.
$$

Use a subset of $B$ as the label of $i$.
For $i\in A$ take $U_i=N_B(i)$, for $i\in B$ take $U_i=\{i\}$.
Group by side and the two ordered degrees, towards the other side
first and towards $C$ second. Let $D$ run over the groups.
For each $k\in B$ form the two columns

$$
Z_D(k)=\sum_{i\in D} \big(b[k\in U_i]-|U_i|\big)Y_i.
$$

The matrix is $100/b$ times the sum over $k$ of the real Gram
of all these columns. Average over orders of the given sizes.
This is the same as taking the covariance over the $b$ possible
choices of the partner after centering each column on its mean,
with the factor $b$ inside $Z_D(k)$ clearing the denominator.

## Existing coordinates suffice

Expanding the product shows that each pair contributes its real
cross Gram times 100 and

$$
b|U_i\cap U_j|-|U_i||U_j|.
$$

For two $A$ marks this is the [first matching kernel](JOINT_HARMONIC.md).
For two distinct $B$ marks the factor equals $-1$.
For one mark $i$ in $A$ and one $j$ in $B$ it equals
$b[i\sim j]-d_B(i)$. In particular, this last factor is constant
on the nonedges with fixed ordered degrees. This is what allows
the [quotient products](JOINT_QUOTIENT.md) to enter.

* A repeated mark in a context of size $n$ has multiplicity $n$.
  The diagonal Gram uses $p_i,p_i^2$ and $\|C f_i\|^2$ from the
  [root moments](JOINT_SPECTRAL.md). Use the factor $d_B(i)(b-d_B(i))$
  on the $A$ side and $b-1$ on the $B$ side.
* For distinct marks on one side use multiplicity $n(n-1)$.
  Take the combinations $(0,0,1)$ and $(-1,2,2)$ of each triple
  of columns in the [same-context Gram](JOINT_REVIEW_CENTERED.md#two-marks-in-one-context).
  This works on both sides by keeping $C$ in last place.
* For opposite sides the [cross Gram](JOINT_REVIEW_CENTERED.md#two-marks-across-contexts)
  on an edge has multiplicity $ab$. Its nonedge counterpart already
  incorporates that multiplicity as a sum over all pairs of those degrees.

Build one matrix per ordered shape after installing the full quotient,
incidence and covariance coordinates.

Use `review_joint_contact.apply(s)`. For $(10,10,11)$ this
adds just three matrices. There are no additional unknowns.

## Verification

Run `python3 -B -S review_joint_contact_control.py`.
The check evaluates every real label by direct membership and
computes its dot products before averaging, without using the
intersection formula. All 1,200 entries on the
[formal complex example](review_joint.py) agree as identities only.
On H33 and its two labelled refinements all 48, 648 and 1,840
entries respectively agree. All matrices on those three physical
examples pass rational Schur complements. No exclusion follows
from the controls alone.

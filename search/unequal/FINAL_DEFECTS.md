# A four-regular pair of tens is impossible

**Result (computer-assisted).** In a three-context GHZ realization,
two positive ten-event contexts cannot have a four-regular pair in
any triangle-free extension. This holds in every dimension over
either field, for arbitrary probabilities and arbitrary third-context
size. Together with the [cubic exclusion](../../exclusions/95-cubic-analytic.md)
this rules out a regular pair whenever its degrees lie in $\{3,4\}$.

The [lower bound](ONE_DEFECT.md) and
[upper bound](REGULAR_MOMENT.md) leave only two or three exceptional
pairs per side. Here we exclude both using local codegree profiles and
an integer square-root bound. We never list the possible bipartite
incidence matrices.

## One side suffices

For the incidence matrix $H$, take the side guaranteed by
[reflection](FOUR_REGULAR.md) and orient $H$ with this side as rows.
Use
$$
G=HH^T-3I-J,\qquad M=3I+G-J/2.
$$
Since $p_i\le1/9$ and $\sum p_i=1$, the weighted diagonal bound on
this side implies that for some omitted index $o$,
$$
\sum_{i\ne o}(\sqrt M)_{ii}\ge27/2.
$$
The diagonal of $G$ is zero and each row sums to three. A pair of
codegree zero or three gives the exceptional entry $-1$ or $2$,
recorded by a minus or plus sign. All other entries are zero or one.

For $D=2$ mark all exceptional endpoints. Two intersecting pairs give
the sign choices $--,-+$ up to exchange. The choice $++$ would make
the number $3+a-2b$ of codegree-two partners negative at the common
endpoint. Two disjoint pairs give the three choices $--,-+,++$.
Leave the omitted index free.

For $D=3$ mark also $o$, labeled zero. Use the same
[exceptional-pair assignment and four-moment test](REGULAR_MOMENT.md)
with $d_o=0,1,2,3$ and up to three further pairs. Here $u=2.829$ is
valid since the nonconstant eigenvalues of $M$ are at most eight.
For each remaining pattern mark one additional ordinary vertex in
turn. Record its codegree-two partners among the original marks by
a bit mask. All other marked contacts of that vertex have codegree
one. It can have at most three bits set by its row sum. Test one
mask per orbit of the sign-preserving permutations of the marks
fixing zero. Keep the entire orbit unless the integer test excludes
it. A null certificate simply leaves the pattern or mask available.

## Finishing the codegree counts

Fill ordinary entries among the marks with zeros and ones. Two marks
forming exceptional pairs with a common third mark, and ordinary with
one another, have entry one if the two signs agree and zero otherwise.
Indeed two four-sets in the remaining six columns share at least two,
as do two three-subsets of the same four columns. A four-set avoiding
those columns shares at most one with a set using three of them.

For the other rows use a nondecreasing list of the allowed masks.
Require each marked row sum to be three. Keep the least assignment on
the marks under permutations preserving the signed pairs and fixing
the omitted index when specified. Then keep the least mask list under
those permutations also preserving the assignment. Each unmarked row
with $b$ bits set needs $3-b$ further unit entries. Apply the same
[degree rule](ONE_DEFECT.md) on the unmarked vertices, taking initial
segments among vertices with identical contacts to all earlier rows.
All these steps only exchange labels with the same constraints.

The counts below refer to one-sided codegrees and may include
redundant labelings. A profile comprises the marked entries and
the multiset of masks. The square test is
$\det(3I+G+J)=(\det H)^2$.

| $D$ | $d_o$ | Signed patterns | After first test | Profiles | Completed codegrees | Square determinants |
|---:|:---:|---:|---:|---:|---:|---:|
|2| free |5|5|416|2268|367|
|3|0|17|1|2|16|0|
|3|1|26|3|193|193|75|
|3|2|12|11|267|1171|237|
|3|3|3|3|16|105|32|

## Four integer Newton steps

Necessarily $3I+G$ is positive semidefinite by restriction to the
orthogonal complement of the constants and by its constant eigenvalue
six. Thus $\det(13I+4G)>0$. For the remaining tests start with
$A=B=I$ and update simultaneously four times by
$$
(A,B)\longmapsto(2A^2+2MB^2,\ 4AB).
$$
These are integer matrices, commuting polynomials in $M$.
On each eigenvalue $x\ge0$ the two values remain positive and
their ratio follows $t\mapsto(t+x/t)/2$. Thus $\det B>0$ and
$AB^{-1}\succeq\sqrt M$ without needing invertibility of $M$.
The diagonal numerators of $AB^{-1}$ over denominator $\det B$
are determinants replacing row $i$ of $B$ by row $i$ of $A$.
In all remaining cases their sum omitting $o$, or omitting the
smallest numerator for $D=2$, is strictly below $27\det B/2$.
This contradicts the required diagonal sum.

Run `python3 -B -S final_defects.py` for the
[integer checker](final_defects.py), including the
[225 four-moment exclusions](final_defects.json.gz) verified by the
same residual bound as before. Optional regeneration uses `--generate`.

## Consequence for all degrees

**No regular pair between two positive tens is possible**, even
in a triangle-free extension. In fact each side has an event of
degree at most four, and the pair has an event of degree at least
four by [Theorem 3.22e](../../exclusions/96-subcubic-independent.md).

To see the upper restriction, suppose every row has degree at least
five. For a column $j$ write $u_j$ for the sum of its neighbors'
probabilities. The [sector bound](../audit30/input/inputs.md) gives
$p_j\le f(u_j)$ where $f(u)=u(1-u)/(1+3u)$. Then
$\sum_j u_j=\sum_i p_i d_i\ge5$. Since $f''(u)=-8/(1+3u)^3$
and $f$ decreases for $u>1/3$, Jensen gives
$$
1\le\sum_j f(u_j)\le 10f(\textstyle\sum_j u_j/10)\le10f(1/2)=1.
$$
Thus all columns have probability $1/10$ and every row has degree
five by positivity. Every row now sees probability $1/2$, forcing
all row probabilities to be $1/10$ too. This contradicts even the
two-mark test for a pair of degree-five rows in
[the nearly uniform argument](NEAR_FIVE.md#two-marks).
Transposition gives the same restriction on the other side.

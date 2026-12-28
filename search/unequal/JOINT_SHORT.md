# An eight-certificate proof for degrees three and four

**Theorem.** A positive three-context GHZ realization at $(10,10,11)$ has no maximal triangle-free extension in which every degree towards each other context is three or four. This holds over both fields in all dimensions, without an assumption of equal probabilities.

Run `python3 -B -S joint_short.py` in this directory. The [checker](joint_short.py) rebuilds the rows and checks eight integer contradictions. Four are new, four reuse certificates from the [original proof](JOINT.md#exclusion-of-the-entire-three-or-four-case). Neither the other thirteen tests there nor the sign-design classification is required. The simplification comes from ruling out an event with two degrees of four immediately.

## Counts and proof order

Write $A,B$ for the tens and $C$ for the eleven. Let $u=E_{AB}-30$, $v=E_{AC}-33$, $w=E_{BC}-33$ for the three edge totals. These are nonnegative by counting at the respective endpoints. The total number of degree-four directions starting in the two tens is
$$
q=6+2u+v+w.
$$
Symmetrizing the two tens preserves $u$ and $q$. It suffices to realize the moments by uniformly sampling the allowed orders of the given realization.

| Test | Extra inequality contradicted | Variables | PSD blocks |
|---|---|---:|---:|
| [short44](joint_short44.json.gz) | At least one event has degrees $(4,4)$ | 15,123 | 2,993 |
| [short12](joint_short12.json.gz) | $q\le12$ | 11,410 | 2,156 |
| [short15](joint_short15.json.gz) | $q\ge15$ | 11,410 | 2,156 |
| [short34](joint_short34.json.gz) | $u\ge4$ | 10,794 | 2,156 |
| [tt31](joint_tt31.json.gz) | $u\le1$ | 10,404 | 1,775 |
| [disp](joint_disp.json.gz) | $\sum_{i=1}^9(\lambda_i-1/4)^2\ge23/80$ | 13,376 | 2,723 |
| [min13](joint_min13.json.gz) | $q\le13$ | 10,448 | 1,942 |
| [sum14](joint_sum14.json.gz) | $q\ge14$ | 10,441 | 1,942 |

Here $\lambda_i$ are the squared principal cosines of $A,B$ off the state. The last two tests exhaust the integers.

Once the first test has removed all double fours, the class counts in order $33,34,43,44$ are
$$
(7-u-v,3+v,u,0\ ;\ 7-u-w,3+w,u,0\ ;\ 11-v-w,w,v,0).
$$
For example $A$ has $u$ events of degree four towards $B$ and $3+v$ towards $C$, now disjoint. Keeping nonnegative entries up to exchange of $A,B$ gives 115 possible lists. Both `short12` and `short15` use all of them. The 24 lists with $13\le q\le14$ suffice for `short34`. The original `tt31` needs no previous test. Thus
$$
2\le u\le3,\qquad 13\le q\le14,\qquad v+w\le4.
$$
Eight lists remain. They are all present in both final tests. The larger list in `min13` also allows $u=4$.

## Hypotheses of the reused rows

* The [range rows](joint_range.py) require $2\le u\le5$, at most one double four in $C$ and at most five degree-four directions in $C$. All follow since the last count is $v+w$. The remaining inequality counts an ordered pair in a ten with two or more common neighbors. A [compulsory four-cycle](FOUR_CYCLE.md) gives at least two orders on each side.
* The [cycle inequalities](JOINT_CYCLES.md) require at most three double fours in the tens and at most one in the eleven. With none, a pair sharing three neighbors in **each** opposite context can only have types $34,43$. Identical lists would permit merger. Hence the pair exhibits a one-step inclusion towards the opposite ten. By [one-step uniqueness](ONE_STEP.md) there is at most one such pair in each ten. This proves $G\le2$ directly, replacing `cycles3`.
* The [full square inequality](JOINT_SQUARES_FULL.md) uses $u\le5$ and the stated degree and maximality assumptions. Thus the original `disp` test is applicable. In [the builder](joint_cert.py) it deletes the last inequality of `sum16` before imposing the proposed violation. The [dispersion bound](JOINT_ANGLES.md) gives $\lambda_i<79/100$ for the final two tests. They likewise remove the old last inequality before applying the inventory constraints and testing $q$.

## New rows and arithmetic

The first four tests use the [full joint model](JOINT.md) with screening and full covariance. The neighborhood, frame, rectangle, correlation and terminal tests use the unconditional versions, in particular only the first two [square inequalities](JOINT_SQUARES.md). All four include [capacity](JOINT_CAPACITY.md), the unrestricted [spectral rows](JOINT_ANGLES.md), [simplex](JOINT_SIMPLEX.md), [two-neighbor simplex](JOINT_SIMPLEX_TWO.md), [energy](JOINT_SIMPLEX_ENERGY.md), [reverse-degree](MIXED_LOW_REVERSE.md), [two-ten limits](joint_limits.py), [matching](JOINT_HARMONIC.md) and [tensor](JOINT_TENSOR.md) rows. In the limits the sign Gram defect only has to be nonnegative, immediate from its definition as a sum of squares.

The first test uses [edge balance](JOINT_EDGE_TOTALS.md) alone for the totals. Each later new test omits the double-four types and uses the indicated lists for the [marked inventory](JOINT_INVENTORY.md), the full edge-total ranges, the [population moments](JOINT_MARKED_POPULATION.md) and [integer neighbor counts](JOINT_DEGREE_LISTS.md). The inventories determine the ranges directly. No earlier nontrivial edge cutoff is needed for these four tests. The base count bounds are automatic at degrees three and four.

The [integer verification](JOINT.md#regenerating-the-integer-certificates) uses nonnegative scalar multipliers and factored PSD multipliers, unrestricted equation multipliers and a bound of ten on the absolute values of all coordinates. For the new simplex moments see the bounds in the three simplex notes above. If $b$ is the constant and $r$ the vector of residual coefficients, each test gives $b+10\sum|r_i|<0$. For instance the first gives
$$
-96254193404697867169612+5253245788082420287470<0.
$$
The solver reported numerical errors during generation. The proof uses the checked integer inequalities exclusively. The four new files also passed the [separate arithmetic implementation](audit_joint_cert.py) on the same rebuilt rows.

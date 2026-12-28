# Screening all three contexts at 31 events

Use `joint.problem((10,10,11), lo, hi, covariance="full", screen=True)` after the [30-event exclusion](../audit30/README.md). As elsewhere $[lo,hi]$ constrains all six directions in a maximal triangle-free extension. These tests hold for positive events in arbitrary dimension over either field. The default builder retains the ordering and inputs used by the earlier certificates.

## Event and pair bounds

Use $t_i=10p_i$. Take the minimum of the [sector and degree bounds](JOINT.md#frame-moments) with the following.

* Out of a ten require at least three misses on each side by the [degree bounds](MIXED_HIGH_DOUBLE.md). At degrees six and seven towards the other ten use $t_i\le91/100,68/100$ respectively by [the two-ten bounds](MIXED_HIGH_TENS.md).
* For a direction with a ten on the remaining side use the [two-step table](MIXED_HIGH.md). In a maximal extension the number $m$ of columns reached in two steps through that ten is exactly the number missed in one step. Also apply $9t_i+3M\le5\max(1,m-1)$ with $M$ the sum of $t$ over the intermediate neighbors.
* In a ten an event must have $t_i>2431/9000$ by [reflection](TT_HIGH_STRICT.md), two events have sum at least $10/9$ by the cap on eight others, and [at most one](MIXED_HIGH_PAIR.md) can miss only three on either side. A [singleton excludes a doubleton](../../exclusions/45-leaf-edge.md) on the same side. For the eleven two maxima sum to at most 16 by [the joint degree bound](MIXED_HIGH_BUDGET.md).

Check these on available marks before assembling matrices. In the model retain all three degree budgets, the mass and two-step bounds, and the pair bounds between tens. Multiply the upper bound slack on $t_i$ by $t_i$, $t_j$ and the partner upper bound slack. In a ten multiply the lower bound slack by $t_j$ and each of the two upper bound slacks. In the eleven any pair has $t_i+t_j>2431/9000$ by reflection. Also multiply this inequality by $t_i$.

## Counting possible lists in each cell

For each event outside the two marks, the subset of marks it sees is fixed by its cell. Include the cell seeing neither. Take a source cell of size $n$ and either target. Its members have distinct lists in that target, since otherwise merging gives a smaller realization. The target marks seen are compulsory. The unmarked positions of the target are available only if they see no mark in the source cell's subset, by triangle freedom.

A missed mark in the third context must have a witness by maximality. Unless one of the compulsory positions witnesses this nonedge, some selected unmarked position must see that mark. Let $J$ be the set of marks still needing such witnesses. Let $a_L$ count available unmarked positions seeing no mark of $L\subseteq J$. With $h$ compulsory positions, the number of degree-$d$ lists passing these tests is
$$
\sum_{L\subseteq J}(-1)^{|L|}\binom{a_L}{d-h}.
$$
Allow at most $\lfloor25(s-9)/16\rfloor$ singleton lists for source size $s$, by the leaf deficit. Fill the $n$ slots in order of decreasing degree from the allowed interval. Failure to fill all slots excludes the profile. Otherwise sum the bounds $2/5,22090/23425,710/640,10/9$ on $t$ for degrees one, two, three and at least four. These bounds increase with degree, so the greedy sum is an upper bound. Use the smaller of the two target bounds for each cell. Check that each context can attain total ten, including the marks. Finally use [the degree consistency test](joint_catalog.py).

Enforce the cell upper bounds in the model. The mass in the cell seeing neither mark is the total less the marks in that context and all its other cells. Lower bounds per cell of size $n$ are $2431n/9000$ in a ten, and $2431n/18000$ in the eleven when $n\ge2$, by summing the pair floor.

## Size

Run `python3 -B -S joint_screen.py` for counts up to mark and context exchanges. The unrestricted catalogue falls from 12,589 to **11,268** pair types. At degrees one through five it falls from 3,284 to 3,270. At degrees two through five it remains at 2,879. This limits the value of more screening confined to the high degrees. These are counts of retained local profiles, without any assertion of joint feasibility.

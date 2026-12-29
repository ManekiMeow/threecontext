# Round 13 · 28–29 December 2026

Update on 29 December. [Round 14](ROUND14.md) completed the proposed fresh solve and excluded $YZ$. The coverage below is the historical record of round 13.

**The event minimum is still between 31 and 33.** The minimum dimension stays 20. This round addresses only the [zero-excess case of the plan](PLAN31.md). It gives a stronger necessary condition in that case, without assumptions on uniformity or dimension.

## Exact result

Take a positive $(10,10,11)$ realization over the real or complex numbers. Complete its cross-context support to a maximal triangle-free extension. Degrees count neighbors in one opposite context in the extension, which can include edges of zero overlap. Write $A,B$ for the tens and $C$ for the eleven.

**If every directed degree lies between three and five, there are distinct events $u,v\in A\cup B$ such that $u$ has five neighbors in the opposite ten and $v$ has five in $C$. At least one of the two has only one five.** They may be in the same ten. If a five occurs in $C$, there must therefore be at least three distinct events attaining five.

As a result, the tens have at least **32** edges between them in this regime. Counting from the side containing $u$ gives $5+9\cdot3$. The mixed totals are each at least 33 by counting from $C$. These are counts in the maximal extension.

### Coverage

Use $X$ for a five from $C$, $Y$ for a five towards $C$, and $Z$ for a five between the tens. Each row specifies exactly which families occur. Neither ten is distinguished.

| Families | Ordered pair profiles | Status |
|---|---:|---|
| None | 611 | [One integer certificate](joint_five_34.json.gz), with the [earlier eight](JOINT_SHORT.md) retained |
| X | 979 | [Excluded](joint_five_X.json.gz) |
| Y | 1,073 | [Excluded](joint_five_Y.json.gz) |
| Z | 1,034 | [Excluded](joint_five_Z.json.gz) |
| XY | 1,511 | [Excluded](joint_five_XY.json.gz) |
| XZ | 1,486 | [Excluded](joint_five_XZ.json.gz) |
| YZ | 1,856 | Open, [coincident sets excluded](joint_five_YZ55.json.gz) |
| XYZ | 2,420 | Open, [coincident sets excluded](joint_five_XYZ55.json.gz) |

These are sizes of allowed pair catalogues before identifying symmetries. Each row covers many possible populations. Within the degree range, the only case assumptions are presence or absence of the indicated families and, for the two auxiliary tests, coincidence of the sets supplying $Y$ and $Z$. No total contact number or positive family count is fixed. The last two tests include **any positive number** of double fives in the tens with no other five in those tens. The [proof](JOINT_FIVE.md#the-two-events-can-be-chosen-in-the-tens) uses the distinction between coincident sets and equal cardinalities.

### Replays and audit status

The [condition index](JOINT_INDEX.md) gives the hypotheses, source sites, multiplicities and proof references. Run from this directory with assertions enabled.

```sh
python3 -B -S index_joint.py --domains
python3 -B -S index_joint.py --check
python3 -B -S control_five.py
python3 -B -S control_five_marks.py
python3 -B -S control_intervals.py
python3 -B -S audit_five_control.py --paths
python3 -B -S control_list_variance.py
python3 -B -S control_list_strata.py
```

The index checks all 16 integer files including the earlier eight. For each new one the [separate arithmetic implementation](audit_five.py) also compared every integer residual coefficient and interval endpoint on the same generated model. The first two new cases pass even with the absolute coordinate bound ten. The six other new files use four rounds of outward interval bounds. The index independently reconstructs profile domains. Selected identity and sign checks use H33 and its splits, with the size-specific filters disabled where inapplicable. The formal complex input has an indefinite form and tests algebra only. An independent mathematical audit of every generated row is still outstanding.

## Where the method stalls

The [count products](JOINT_FIVE.md#products-before-averaging) include each active count minus one times each class count, class probability mass and deficit. The [conditional version](JOINT_FIVE_MARKS.md) also uses second moments and projections. Fixing a count replaces these products by equalities. Counts are taken before averaging over the two orders of the tens.

At 33 edges between the tens, either side has $n_4+2n_5=3$. The only possibilities on each side are $(n_3,n_4,n_5)=(7,3,0)$ and $(8,1,1)$. Since $Z$ is required, its only possible counts are one and two. This explains the two count diagnostics. **Neither diagnostic covers any other edge total.**

The numerical work used Clarabel 0.11.1 and a linear fit for the residual. A shifted model allows errors on inequalities and Gram diagonals. In a reduced numerical proposal some Gram blocks are also omitted. The resulting points need not even satisfy the full averaged model. Only the integer replay gives an exclusion.

### Two failed proposals

Both numerical solutions returned `AlmostSolved`. The table gives averaged edge and event counts. The two mixed pairs have the same average because the two tens were exchanged in the sampling. No symmetry of the graph is assumed.

| Proposal | Shift | Dual residual | Edges between tens | Edges per mixed pair | $X$ | $Y$ | $Z$ | Double fives per ten |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [YZ](proposal_YZ.json.gz) | $5.05\cdot10^{-7}$ | $1.20\cdot10^{-6}$ | 33.339 | 34.055 | 0 | 1.577 | 1.914 | 0.00280 |
| [XYZ](proposal_XYZ.json.gz) | $5.59\cdot10^{-7}$ | $3.12\cdot10^{-7}$ | 33.177 | 34.368 | 1.061 | 1.911 | 1.958 | 0.00022 |

For $YZ$ the first fitted LP bound was positive at $3.46\cdot10^{-6}$ and the integer test failed. A second numerical run incorporating [endpoint transfer energy](JOINT_PATH_ENERGY.md) in a compact model reached its time limit after 52 iterations. Its last shift was about $3.69\cdot10^{-6}$ with dual residual $7.85\cdot10^{-6}$. The larger combination of optional tests exceeded the memory budget for a new SDP proposal. The numerical limitations leave the mathematical question open.

### A condition that both points violate

The [variance test](JOINT_LIST_VARIANCE.md) subtracts a known vector mean before taking squared norms. The two list totals over all roots can be read from degrees in reverse. The four summed transfers are all the state, so they vanish after projection off the root span. A stronger version retains both single transfers separately by root degree. It uses the existing quotient and introduces no unknowns.

At scale 100 both scalar differences must be nonnegative. They are strongly negative on both saved points. This test is useful even though the average number of double fives in each point is already very small.

| Proposal | Root size | Sum of squares with factor $a$ | Squared norm of sum | Difference | Degree-resolved difference |
|---|---:|---:|---:|---:|---:|
| YZ | 10 | 167.91 | 321.10 | $-153.19$ | $-335.76$ |
| YZ | 11 | 91.24 | 309.94 | $-218.71$ | $-329.97$ |
| XYZ | 10 | 177.45 | 385.19 | $-207.75$ | $-399.31$ |
| XYZ | 11 | 108.98 | 325.84 | $-216.85$ | $-305.18$ |

Run `python3 -B -S probe_five.py YZ` and `python3 -B -S probe_five.py XYZ` for the stored values. The [two proposals](JOINT_LIST_VARIANCE.md#reusing-the-rejected-points) allow further conditions to be tested without running a solver. A violated inequality on one of these points gives no lower bound on the violation after reoptimization.

### Fitting the old multipliers

For each fixed-count diagnostic at 33 edges, transfer multipliers for identical rows and blocks and drop the others. Use a linear program to bound the remaining error, retaining equations and candidate nonnegative forms with at most 50 nonzero coefficients. For the unrestricted sparse comparison use a cutoff of 36. These runs include the conditional, coverage, packing and transfer groups. When using the two list variance tests, keep their four explicit scalar inequalities even above the cutoff. The size of an LP estimate depends on which rows are retained and on the multipliers carried over. None of these diagnostics solves a fixed-count SDP from scratch.

| Transferred proposal | $Z=1$, 33 edges | $Z=2$, 33 edges | Unrestricted sparse comparison |
|---|---:|---:|---:|
| YZ | $+5.34\cdot10^{-6}$ | $+5.35\cdot10^{-6}$ | $+2.98\cdot10^{-5}$ |
| XYZ | $+3.26\cdot10^{-5}$ | $+3.51\cdot10^{-5}$ | $+1.20\cdot10^{-4}$ |

The two $YZ$ fixed-count estimates in the table predate the variance tests. The $XYZ$ fits and both unrestricted sparse comparisons included both variance tests. Repeating the $YZ$ fixed-count fits with both variance tests left the $Z=2$ estimate unchanged at the precision shown. For $Z=1$, HiGHS returned `Unknown` twice, including a retry with looser numerical tolerances. No bound was taken from either attempt.

Positive estimates mean the fit failed to certify a contradiction. They establish neither feasibility nor infeasibility. Two larger fits without a sparsity cutoff reached their time limits. These were the unrestricted $XYZ$ fit following the compact proposal and a second $YZ$ fit with the coverage, packing, transfer and basic variance tests. Neither returned an LP bound or an integer file.

## Decision

Keep the other eight excess cases paused. The next test is to solve **the smaller $YZ$ model afresh with both variance conditions inside the SDP**, allowing all counts, then try $XYZ$ only if the result warrants it. The [standard generator](joint_five_solve.py) accepts the following options for that first test.

```sh
python3 -B joint_five_solve.py YZ --lean --compact --cycles --triples --paths --frames \
    --conditional --variance --strata --localize --intervals --save YZ-new.npz --out YZ-new.json.gz
```

This is a suggested future run. The assembled verification model has 39,273 coordinates, 9,369 equations, 60,797 nonnegative forms and 7,522 Gram blocks. Preserve any output and [check it independently](JOINT_FIVE.md#numerical-proposal-and-integer-check) using the following command if a certificate is generated.

```sh
python3 -B -S audit_five.py YZ --localize --cycles --triples --paths --frames \
    --conditional --variance --strata --file YZ-new.json.gz --compare
```

If a proposal still survives, compare its actual violations before branching again. The old points have very few double fives, so further exclusions specific to double fives alone would miss their main features.

Even a complete exclusion in $[3,5]$ would leave extensions with a degree at least six or a degree one or two. The [previous checkpoint](CHECKPOINT31.md) covers what is known there. The two triples at 32 events also remain open.

# Round 14 · 29 December 2026

Update on 29 December. [Round 15](ROUND15.md) completed the proposed solve and excluded $XYZ$. The coverage below records round 14.

This tests the [round 13 decision](ROUND13.md#decision) for
$(10,10,11)$. The regime is a maximal triangle-free extension with all
directed degrees between three and five. Both families left by round 13 have
a degree five between the tens ($Z$) and from a ten to the eleven ($Y$).
In $YZ$ there is no degree five from the eleven. In $XYZ$ there is one
or more ($X$). Real and complex realizations of any dimension are
included.

## Result

**The unrestricted $YZ$ family is excluded.** Among maximal extensions
with all directed degrees in $[3,5]$, only $XYZ$ remains. In particular
at least three distinct events attain five, including one in the
eleven, and the extension has at least 100 edges. See the [proof and
arithmetic](JOINT_FIVE.md#a-five-must-also-start-in-the-eleven).
This gives seven of eight directional exclusions. Coincident sets in
the tens are also excluded within $XYZ$.

Degrees count neighbors in the extension,
including possible zero overlaps. The $[3,5]$ hypothesis matters.
The other degree regimes at 31 events and both triples at 32 remain
open. The overall bounds stay $31\le n_{\min}\le33$ and $d_{\min}=20$.

### Two proofs of the same exclusion

* The [indexed proof](joint_five_YZ.json.gz) uses ordinary and
  degree-resolved variance. The [full index](JOINT_INDEX.md) replayed
  all 17 files, including the eight earlier short cases. All row sites
  and multiplicities matched. In $YZ$ both ordinary and both
  degree-resolved Grams have nonzero multipliers.
* A [simpler proof](joint_five_YZ_variance.json.gz) uses **ordinary
  variance alone among the new list tests**. The two Grams of order
  six and their scalar rows suffice in combination with the previous
  model. I obtained it by moving the approximately constant transfer
  coefficients to these six columns, putting the remainder on existing
  incidence Grams and refitting. See the [reduction and
  replay](JOINT_FIVE.md#the-ordinary-variance-test-suffices-for-yz).
  It is an alternative proof, outside the count of 17.

For both files the separate integer implementation checked every
residual coefficient and interval endpoint against the primary
implementation. It uses the same model generator. The independent
mathematical checks on the two list families are described below.

## What was actually tested

The main run started afresh in $YZ$, with all counts and edge totals free, with both
[variance tests](JOINT_LIST_VARIANCE.md) in the SDP. This is the command
from the plan with three solver threads. It uses Clarabel 0.11.1.

```sh
python3 -B joint_five_solve.py YZ --lean --compact --cycles --triples --paths --frames \
    --conditional --variance --strata --localize --intervals --threads 3 \
    --save YZv.npz --out YZv.json.gz
```

There are 39,273 coordinates including the constant and 9,369 equations,
of which the numerical solve retains 7,527. The proposal has 53,959
nonnegative forms and 7,215 PSD blocks. The model for fitting and
verification has 60,797 and 7,522 respectively. The old $YZ$ solve used
a different subset of constraints. It omitted the conditional and both
variance groups and retained more of the older Gram blocks. Comparing
the two solves cannot isolate the effect of variance alone.

The solver returned `AlmostSolved` after 59 iterations and about
4,184 solver seconds. The shifted primal and dual values were
$6.35136\cdot10^{-6}$ and $6.29466\cdot10^{-6}$, with dual residual
$4.86\cdot10^{-7}$. The [saved primal](proposal_YZv.json.gz) is an
approximate point of the shifted proposal. Its six-column tests pass
even though the whole unshifted model is impossible.

The published proof comes from the quick coordinate fit on the
saved multipliers. The run used 24 sweeps per stage on cached matrices,
then rounded factors at $10^{16}$. The first fit stage still had
a positive interval estimate. The second gave a negative estimate
near $-1.58\cdot10^{-6}$ and integer replay succeeded. The command
above starts the separate linear program fit automatically. To skip
that fit, replace `--out YZv.json.gz` with `--save-only`. The
published generator's `--quick` option uses the same method with
different numerical defaults. Reloading the same dual with the
published defaults also passed integer verification. The separate
linear program ran until the time limit and returned no result.
To verify either published proof directly use the exact replay commands
in the linked proof sections.

An exploratory reduction replaced many Gram constraints by scalar
directions selected from an older dual. Its small numerical objective
was misleading. The resulting point violated more than two thousand
Gram conditions from the earlier proposal. No conclusion or
proof depends on this experiment.

## Does the method transfer?

A direct test reuses just the two final six-column variance multipliers
and their scalar rows of the **simpler** proof. For each root size
divide the weighted score by its total multiplier trace, including
$34$ times the scalar weight since $\|(3,3,2,2,2,2)\|^2=34$. These
scores must be nonnegative. Run
`python3 -B -S probe_variance_score.py` for the [exact decimal
evaluation](probe_variance_score.py), rounded for display.

| Saved point | Root ten | Root eleven |
|---|---:|---:|
| [Old YZ](proposal_YZ.json.gz) | −3.8045 | −4.5235 |
| [Old XYZ](proposal_XYZ.json.gz) | −4.3994 | −4.5544 |
| [Fresh YZ](proposal_YZv.json.gz) | 0.000057 | 0.000060 |

The test transfers to both old points. Its small positive values
on the new one illustrate the limit of such diagnostics. Only
the combination with the other model rows proves $YZ$ impossible.
The [earlier scalar cut](JOINT_LIST_CUT.md#transfer-to-the-fresh-solve)
from the joint projected means still separates the fresh point, even
after freeing all mixed products. This gives another option if the
ordinary test stalls in $XYZ$.

## What makes the split by degree informative?

1. [Independent reconstruction](JOINT_LIST_VARIANCE.md#coefficient-audit-of-the-two-open-directions)
   of both variance tests matched all 1,656 Gram entries and eight scalar
   forms across $YZ$ and $XYZ$. This check does not audit every other
   constraint of the joint model.
2. [The compact proposal](JOINT_LIST_COUPLING.md) releases all 172 mixed
   products in $YZ$ and all 268 in $XYZ$ before the degree split. A
   change to one of them passes both degree-dependent scalar rows on
   each old proposal. Ordinary variance still fails. At the matrix level
   only one scalar links the choices at the two root sizes in this
   restricted completion problem.
3. [At one root size](JOINT_LIST_PENCIL.md), adding the local mean Gram
   still permits exact elimination of the mixed products by a family
   depending on one positive real parameter. This covers the two
   specified Grams and includes singular auxiliary blocks.
4. [A Gram of order 18](JOINT_LIST_MEANS.md) spans six directed weighted
   means projected into the three contexts. It accounts for most of
   the increase in the shift on the stratified tests at fixed old
   moments. Exact ranks show that it connects the variance and
   [centered frame](JOINT_LIST_FRAMES.md) tests, whose mixed entries
   otherwise change independently. A [14-column alternative](JOINT_LIST_BALANCE.md)
   uses no mixed products.
5. [Integer sums of squares](JOINT_LIST_CUT.md) give a separate scalar
   inequality in ordinary coordinates for each archive, with exact
   cancellation of every mixed product. Each inequality rejects an
   entire box of radius $10^{-6}$ around the respective old point.
   This radius is coordinate dependent. Neither box covers all
   possible ordinary moments.

The optional flags `--means`, `--list-frames` and `--balance` add
the corresponding tests to a directional solve and its checker.
`--resolve` retains the small nonedge blocks in a lean proposal.
They are already present in the checker. The [quick fit](JOINT_FIVE.md#faster-fitting-by-coordinate-updates)
recovered a strict integer bound from the archived $Z$ dual as a control.
For future bounded solves, [a solver limit](JOINT_FIVE.md#keeping-a-time-limited-iterate)
can return a numerical iterate before a hard process deadline.

## Checks

Run from this directory. The integer cut replays are in the
[separate note](JOINT_LIST_CUT.md). The optional numerical probes
require SciPy, NumPy and Clarabel.

```sh
python3 -B -S audit_list_variance.py YZ XYZ
python3 -B -S audit_list_coupling.py YZ XYZ
python3 -B -S control_list_balance.py
python3 -B -S control_list_frames.py
python3 -B -S control_list_means.py
for case in YZ XYZ; do
    python3 -B -S audit_list_pencil.py "$case"
    python3 -B -S audit_list_means.py "$case"
    python3 -B audit_list_pencil.py "$case" --probe
    python3 -B probe_list_means.py "$case"
done
```

The three new direct controls check 1,632 formal complex entries and
4,683 entries on H33 and its two refinements, with 27 integer PSD
checks on the latter. The formal example has an indefinite form and
tests identities only.

## Next decision

**Try $XYZ$ with all counts free.** Use the same averaged model and
ordinary variance first. This change alone can be made relative to the
older $XYZ$ numerical run. There is also a reason to run the larger
combination if this first test fails. The small mean Gram connects
degrees that the split otherwise leaves free, the ordinary test does
not exploit the full degree information, and the extra matrix tests
use no new variables.

I assembled both proposals through the solver's symbolic factorization.
No new $XYZ$ optimization or certificate was completed. Both have
50,410 coordinates including the constant and 11,117 equations before
numerical selection, of which 9,130 are retained.

| Compact $XYZ$ proposal | Nonnegative forms | Triangular Gram entries | Predicted nonzeros of factor $L$ |
|---|---:|---:|---:|
| Round 13, without variance | 70,621 | 365,100 | 424,290,598 |
| With ordinary variance | 70,623 | 365,142 | 487,097,390 |
| With all five list options below | 70,629 | 366,894 | 500,990,284 |

The extra four options raise the predicted factor size by about 2.9%
over ordinary variance. This is a structural estimate. The number of
iterations, numerical stability, peak memory and runtime may differ
substantially. The old $XYZ$ run took about 7,666 solver seconds on
two threads, longer than the time remaining after the $YZ$ proof.

```sh
python3 -B joint_five_solve.py XYZ --lean --compact --cycles --triples --paths --frames \
    --conditional --variance --localize --intervals --threads 3 --quick \
    --save XYZv.npz --out XYZv.json.gz
```

For the larger combination add `--strata --means --balance --list-frames`
and choose fresh output names. For a produced certificate use
`audit_five.py XYZ --localize --cycles --triples --paths --frames
--conditional --variance --compare --file XYZv.json.gz` with the same
additional list options if applicable. Retain all $XYZ$ profiles and
impose no contact or count equalities.

Even success on $XYZ$ would exclude only extensions with every degree
in $[3,5]$. An eventual proof for 31 events must also address lower
degrees and the positive-excess cases from the [previous checkpoint](CHECKPOINT31.md).

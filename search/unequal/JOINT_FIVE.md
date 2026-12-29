# Which contexts can have degree five?

**[Conclusion](#exclusion-of-degrees-three-through-five)** — Every maximal extension has a directed degree outside $[3,5]$. The intermediate restrictions below record the steps in the proof.

See the [plan](PLAN31.md) and the [prior 3–4 result](JOINT_SHORT.md). Consider a maximal triangle-free extension at $(10,10,11)$ with all six directed degrees between three and five at every applicable vertex. Thus every event has two degrees in this range. Use [joint_five.py](joint_five.py). The case label lists **exactly** the families present. The label `34` means that no five occurs.

* $X$ counts events in the eleven with a five towards at least one ten.
* $Y$ counts events in the two tens with a five towards the eleven.
* $Z$ counts events in the two tens with a five towards the opposite ten.

Each count is invariant under exchange of the tens. A double five in a ten contributes once to $Y$ and once to $Z$. In the eleven a hypothetical double five would contribute once to $X$, though strict expansion already rules it out. Pair profiles are filtered on both endpoints, followed by the usual requirement of partners in each view. If $Z$ is absent and another family occurs, we also impose the two basic [common-neighbor tests](JOINT_SQUARES.md), which only need the degree cap between the tens. No conclusion of the 3–4 proof enters this model.

## Products before averaging

Use the full [population table](joint_population.py), with labels $i$ specifying a context and the two degrees in increasing order of **target context index**. For a graph, let $n_i$ be the class size and $t_i=10\sum_{a\in i}p_a$. The table gives averaged products between marks $1,n_i,t_i$ in the same graph. Each family count $N$ is a sum of the appropriate $n_i$. For every named family the following quantities are pointwise nonnegative.

* $(N-1)u$ for $u=1,n_i,t_i,10n_i-9t_i$. The last mark is $10\sum_{a\in i}(1-9p_a)$, nonnegative by the individual probability bound.
* $(N-k)(N-k-1)$ for integers $1\le k<11$ for $X$, or $1\le k<20$ otherwise. Integrality suffices.
* $(N-1)(N'-1)$ for distinct active families, even when they share an event.

Fixing $N=m$ replaces the first group by equalities $(N-m)u=0$. Fixing the number $E$ of contacts between the tens adds $(\sum_{i\text{ in first ten}}d_{i,0}n_i-E)u=0$ for $u=1,n_i,t_i$. The sum equals the contact count on either side. None of these products multiplies two separately averaged values.

Run `python -B -S control_five.py` for direct rational population checks of all seven directions, including swapped tens and deliberately inconsistent fixed totals. These synthetic populations test the formulas only.

## Numerical proposal and integer check

[The proposal script](joint_five_solve.py) minimizes a common scalar and diagonal relaxation with Clarabel. It uses no test specific to the earlier 3–4 proof. After projecting the proposed multiplier matrices onto the PSD cone, [a linear program](joint_five_polish.py) tries to bound the remaining linear form by adding equations, scalar inequalities, Gram diagonals and selected squared norms of sums and differences of two columns. These last additions change the proposed matrices only. The final proof uses integer triangular factors rounded after this step. Numerical convergence, equality selection, chosen directions and the LP bounds used in fitting are irrelevant to validity.

[The verifier](joint_five_check.py) rebuilds the exact model and uses the [integer residual routine](../degree30/verify.py). Each accepted file gives unrestricted integer equation multipliers, nonnegative integer inequality multipliers and integer factors $L$ for the matrix multipliers $LL^\top$. The resulting form $b+\sum_j r_j x_j$ is nonnegative. By default the check requires $b+10\sum_j|r_j|<0$ as [before](JOINT_SHORT.md). It includes [unit bounds](JOINT.md#regenerating-the-integer-certificates) for words, projected incidence entries and cross terms. No interval computation is needed in this mode.

### Optional bounds proportional to class frequency

For `--localize` multiply each pointwise bound below by the indicator of the root degree, then average. If $x$ is the corresponding averaged coordinate and $f$ its class frequency, add $Kf\pm x\ge0$.

The [direct control](review_joint_localize.py) evaluates every added scalar row on H33, the asymmetric split and the all-unequal split. All 276, 1,236 and 3,016 comparisons respectively pass. The degree and minimality filters are disabled for these controls.

* $K=1$ for [words](JOINT_SPECTRAL.md) and [incidence](JOINT_INCIDENCE.md) entries `inc_A`. The words act on a unit vector by contractions. The incidence entries are inner products of projections of event vectors or orthogonal partial sums of event vectors. Both arguments have norm at most one.
* $K=10$ for [simplex](JOINT_SIMPLEX.md) entries. Each ordinary column is an orthogonal partial sum or a projection of such a sum. The cross entries scale by ten. The split diagonal quantities are also bounded by ten since $\sum_y\|P_y R\|^2\le1$ and $\sum_{y,b}\|P_y f_b\|^2\le\sum_b p_b\le1$ on a side.
* $K=10$ for [simplex energy](JOINT_SIMPLEX_ENERGY.md). Before scaling, $|D_G|\le\sum_b|\alpha_b|\le1$, $|U_G|\le1$ by contraction and $0\le Z_D\le p_x\sum_b z_{xb}\le1$.
* $K=4$ for [rectangle mixtures](JOINT_RECTANGLE_COV.md) by the pointwise Cauchy bound there.

The flags `--cycles` and `--triples` add the [four-cycle](JOINT_TRIPLES.md) and [three-list](JOINT_TRIPLES_LISTS.md) rows respectively.

### Optional interval arithmetic

With `--intervals` the checker instead starts all unknowns unbounded, fixing just the constant to one. It runs four sweeps of [outward interval propagation](joint_intervals.py), using integer endpoints divided by $D=2^{50}$. In a scalar constraint $\sum c_j x_j\ge -s/D$, let $B$ be the sum of $s$ and the upper bounds on all terms in units of $1/D$. For $c_j>0$, subtract $\lceil B/c_j\rceil$ from the current upper endpoint to obtain a lower bound. For $c_j<0$ add $\lceil B/|c_j|\rceil$ to the lower endpoint to obtain an upper bound. With just one unbounded term, use the other terms directly and round outwards. A single pass uses only the maximizing endpoints for that row, which it leaves unchanged.

Use both signs of equations and nonnegativity of Gram diagonals. If the upper bounds for two diagonals are $u/D,v/D$, use both signs of the off-diagonal with $s=\lceil\sqrt{uv}\rceil$. A zero diagonal suffices even when the other upper bound is infinite. No discretization of the unknowns is assumed. The verifier requires
$$
 Db+\sum_j\max(r_j\ell_j,r_j u_j)<0
$$
for the resulting integer endpoints. Run `python -B -S control_intervals.py` to check two rational boundary points and the zero-diagonal implication.

## One certificate for degrees three and four

**Proved.** No positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension with all directed degrees three or four. This is the conclusion of the [eight-test proof](JOINT_SHORT.md), now obtained directly. No prior inventory, threshold, sign design or exclusion of double fours is used.

Run `python3 -B -S joint_five_check.py 34 --localize --cycles` in this directory. The [single file](joint_five_34.json.gz) has 15,123 variables and 2,993 Gram blocks in its model. Including the two four-cycle rows and the frequency bounds above, the check gives
$$
0\le b+\sum_j r_j x_j
\le -95726897408320852025389+89195047382248321685590
=-6531850026072530339799<0.
$$
The [independent factor-column arithmetic](audit_joint_cert.py) returned the same integers. As a cross-check, `--intervals` also succeeds, starting unbounded with no blanket coordinate cap. There were no forced zero coordinates after four sweeps.

The numerical proposal used `joint_five_solve.py 34 --localize --cycles --triples`. The eight last multipliers for the three-list tests were all zero, so they and those rows were removed before the final replays. The solver reported `AlmostSolved` for the shifted model. The first attempt with diagonal corrections alone and no new scalar rows failed to separate.

## Degree five confined to the eleven

**Proved.** Suppose a positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension whose directed degrees are all in $[3,5]$. Then **some event of a ten has five neighbors in another context**.

Indeed, otherwise either all degrees are three or four, excluded above, or at least one five occurs in the eleven and all such events belong to the eleven. The latter is exactly case $X$. Run `python3 -B -S joint_five_check.py X --localize`. The [certificate](joint_five_X.json.gz) covers every positive value of the count $X$ together, with 22,398 variables and 4,314 Gram blocks. Ordinary residual arithmetic gives
$$
0\le b+\sum_j r_j x_j
\le -1092483883578955090776703+101245020589994567332360
=-991238862988960523444343<0.
$$
The independent factor-column expansion returned the same integers. There is no assumed bound on the number of contacts beyond the model constraints and no fixed count. The basic two-ten square rows apply because the degrees between the tens are at most four. The $X$ certificate does not invoke the 3–4 result. Only the displayed implication combining the two cases needs both.

For generation use `joint_five_solve.py X --threads 2 --localize --cycles --triples`. The numerical shift was about $0.0001465$ with status `AlmostSolved`. All ten extra multipliers for cycles and triples were zero and omitted with their rows in the final file. The check is independent of the optimizer and the shift.

## Larger proposals and optional tests

The [source and proof index](JOINT_INDEX.md) traces the rows of each test. The [independent review](JOINT_REVIEW.md) checks the complex algebra of the newer conditions. The flag `--paths` adds [marked paths](JOINT_TRIPLES_STARS.md), [outside deficits](JOINT_TRIPLES_OUTSIDE.md), [centered amplitudes](JOINT_TRIPLES_AMPLITUDE.md) and [neighbor differences](JOINT_REVIEW_DEFECT.md). It introduces no coordinates.

For larger cases `joint_five_solve.py --lean --cycles --triples` followed by the case label retains the equations and scalar rows of the core model. It omits selected Gram families in the numerical SDP only. These are the five neighborhood modules, the harmonic and quotient modules and both terminal modules listed in `lean_proposal`. The two four-cycle rows and eight three-list rows enter this SDP, as do the extra path tests if requested. The proposal restores the omitted matrix slots with zeros before the LP, which sees the full model including the applicable bounds. The integer checker always reconstructs the complete requested model. Failure of a restricted numerical proposal gives no feasibility conclusion.

The optional `--frames` uses the [two projected lists](JOINT_REVIEW_FRAME.md) and [four two-edge path sums](JOINT_TRIPLES_PATHS.md) at a root. These use existing coordinates. In a lean proposal the path and frame flags are also used in the initial SDP.

The optional `--conditional` adds [count-weighted sector Grams](JOINT_FIVE_MARKS.md), [private list consistency](JOINT_TRIPLES_PRIVATE.md), [frame and trace bounds on both lists](JOINT_REVIEW_TOTAL.md) and [the ordered defect determinant](JOINT_DEFECT_PAIR.md). All four use existing coordinates. In particular the triple subtraction assumes the extension is maximal. The frame bounds use the target shape. The same flag works with exact counts and the 33-contact diagnostic. In a lean proposal it acts before the numerical solve. The single proofs for `34` and `X` are unchanged.

## A five in the eleven forces one between the tens

**Proved.** Suppose a positive $(10,10,11)$ realization over either field in any dimension has a maximal triangle-free extension whose directed degrees are in $[3,5]$. If some event in the eleven has five neighbors in a ten, then some event in a ten has five neighbors in the opposite ten.

To prove this, assume $X>0$ and $Z=0$. The case $Y=0$ was excluded by [the X certificate](#degree-five-confined-to-the-eleven). The only other case is $XY$, meaning $X,Y\ge1$ simultaneously, without prescribed counts or a fixed contact total. The [XY certificate](joint_five_XY.json.gz) excludes exactly this case. The common-neighbor tests apply between the tens since $Z=0$. This proof of the $XY$ exclusion itself uses no preceding directional result.

Run the two checks from this directory.

```sh
python3 -B -S joint_five_check.py XY --localize --cycles --triples --paths --frames --intervals
python3 -B -S audit_five.py XY --localize --cycles --triples --paths --frames --compare
```

The system has 33,004 coordinates, 8,494 equations, 49,700 scalar inequalities and 6,289 Gram blocks. Use [outward interval propagation](#optional-interval-arithmetic) with $D=2^{50}$. The resulting integer upper bound is
$$
\begin{aligned}
0\le D\left(b+\sum_j r_j x_j\right)
&\le -137331624228728177347096117325292634112\\
&\quad+43607806070576901712932954631757614021\\
&=-93723818158151275634163162693535020091<0 .
\end{aligned}
$$
[Independent factor-column and interval arithmetic](AUDIT_FIVE.md) reproduced every residual coefficient, every endpoint and the final bound. No coordinate was forced to zero. The uniform absolute cap ten alone does **not** certify this particular file.

For the proposal, the lean SDP included the cycle and three-list constraints. The LP then added localization, the path and frame checks. This corresponds to the following two commands. Only the integer checks above decide success.

```sh
python3 -B joint_five_solve.py XY --lean --cycles --triples --save XY.npz --save-only
python3 -B joint_five_solve.py XY --load XY.npz --localize --cycles --triples --paths --frames --intervals --out XY.json.gz
```

In particular, among extensions with all degrees in $[3,5]$, the **only** remaining alternative to a five between the tens is $Y$ alone. The result gives no restriction on the location of fives when a degree one, two or at least six occurs.

### A smaller numerical option

With `--lean --compact` the numerical proposal also omits Gram blocks from `degree30/twice.py`, `joint_tensor.py`, `joint_split.py`, `joint_simplex_two.py` and the refinement blocks whose first row vanishes past index eight. All omitted multipliers start at zero in the full model. This option is for memory and time constraints. No equivalence to the full relaxation is assumed. The proofs of `34`, `X` and `XY` did not use this option. Use `--save-only --save FILE` to stop after recording a numerical proposal, which is not an integer certificate.

The optional `--coverage` adds [private-list thresholds](JOINT_TRIPLES_THRESHOLD.md), [witness counts](JOINT_TRIPLES_WITNESS.md), [projected partners at mixed contacts](JOINT_FIVE_MARKS.md) and [exterior products](JOINT_REVIEW_WEDGE.md). It can be combined with `--conditional`. The two triple tests use maximality. The contact weights require at least three neighbors from the eleven to each ten. Each test uses only existing coordinates.

## A five between the tens and another direction involving the eleven

**Proved.** For a positive $(10,10,11)$ realization over either field in any dimension, take any maximal triangle-free extension with all directed degrees in $[3,5]$. Then
$$
Z\ge 1,\qquad X+Y\ge 1.
$$
This forces **two directions** with degree five. In case $YZ$ a single event of a ten with degrees $(5,5)$ could contribute to both counts. The conclusion alone does not force distinct events.

**Proof.** If $Z=0$, then [the preceding result](#a-five-in-the-eleven-forces-one-between-the-tens) gives $X=0$. The [3–4 result](#one-certificate-for-degrees-three-and-four) gives $Y\ge1$. This is precisely case $Y$, contradicted by [the first file](joint_five_Y.json.gz) below. Now $Z>0$. If $X+Y=0$ we have precisely case $Z$, contradicted by [the second file](joint_five_Z.json.gz). These five direct tests leave only $XZ,YZ,XYZ$. There is no restriction to a particular number of contacts or fives.

Each of the two new files is a direct separation. No earlier directional exclusion or fixed population is used in their construction. The basic common-neighbor inequalities apply only to $Y$ here. Rebuild the models and run the [separate arithmetic audit](AUDIT_FIVE.md) as follows.

```sh
for case in Y Z; do
    python3 -B -S joint_five_check.py "$case" --localize --cycles --triples --paths --frames --intervals
    python3 -B -S audit_five.py "$case" --localize --cycles --triples --paths --frames --compare
done
```

| Case | Coordinates | Equations | Scalar inequalities | Gram blocks |
|---|---:|---:|---:|---:|
| $Y$ | 24,353 | 7,004 | 36,255 | 4,665 |
| $Z$ | 23,462 | 6,884 | 35,256 | 4,551 |

For each row of this table the combination is nonnegative, yet after multiplication by $D=2^{50}$ it is bounded above as follows.
$$
\begin{aligned}
Y:\quad &-445945113605185698371905418523207270400\\
        &\quad+6672676878293314037636831776337869159\\
        &=-439272436726892384334268586746869401241<0,\\[4pt]
Z:\quad &-13604645088217446406476369332065533952\\
        &\quad+1988784623842368181634267668392225448\\
        &=-11615860464375078224842101663673308504<0.
\end{aligned}
$$
The independent comparison agreed on all residual coefficients and interval endpoints. Neither file passes the absolute bound ten alone. Four sweeps starting with unbounded coordinates suffice without any forced zero coordinate.

For either case the proposal used `joint_five_solve.py CASE --lean --localize --cycles --triples --paths --frames --intervals`. The first attempts without the additional path and frame conditions in the SDP had failed to separate. The improved shifts were approximately $3.96\cdot10^{-5}$ and $1.22\cdot10^{-6}$ respectively. These numerical values are not inputs to the proof.

For `--packing` use [the packing of almost disjoint lists](JOINT_TRIPLES_PACKING.md) and [centered pair Grams](JOINT_REVIEW_CENTERED.md). The packing uses distinct neighbor lists by minimality and a degree floor of three towards the final ten. Centering uses the first and second moments of both events in each pair and the full quotient coordinates. Neither option adds new coordinates.

The optional `--transfer` adds [endpoint-resolved transfer energies](JOINT_PATH_ENERGY.md), [centered labels for all three sources](JOINT_TRIPLES_ANCHOR.md), [missed four-cycles](JOINT_TRIPLES_MISSED.md), [projected partner lines](JOINT_REVIEW_BESSEL.md) and [the covariance of the marked partner](JOINT_REVIEW_CONTACT.md). It can follow any preceding group, including in an exact-count test. It adds no new coordinates and makes no further graph restrictions.

The optional `--variance` tests [the variance of the projected lists](JOINT_LIST_VARIANCE.md) around their actual mean over all roots. It adds two matrices of order six and one explicit squared norm per matrix without adding variables. The stronger `--strata` option [retains the root degrees](JOINT_LIST_VARIANCE.md#keeping-each-root-degree-separately) in the two transfer columns. It can be used alone or with `--variance` for both scalar tests.

## Can one event supply both required fives?

If there is just one event of maximum degree five, it belongs to a ten and has degrees $(5,5)$. This follows from $Z\ge1$ and $X+Y\ge1$. The auxiliary test `YZ55` allows **any positive number** of such events and forbids a five at every other type of event. In particular $X=0$, and $Y=Z$ count the very same events. Use the $YZ$ presence and conditional rows unchanged. Their products continue to hold for coincident counts. The common-neighbor bounds requiring degrees at most four between the tens are unavailable.

There are 761 ordered pair profiles before identifying symmetries. [The independent domain check](index_joint.py) reaches the same list by deleting all singly occurring fives from the 1,856 profiles of $YZ$. This additional test overlaps the directional split. Its [exclusion below](#two-distinct-events-must-reach-five) forces a five at an event whose other degree is three or four and therefore at least two distinct events reaching five.

For the analogous question about two distinct events **in the tens**, include the test `XYZ55`. Require $X,Y,Z$ all positive and restrict fives in the tens to $(5,5)$. Fives in the eleven are allowed in either direction. The domain check produces 1,171 ordered profiles. The two labels with suffix `55` test coincidence of the *sets* counted by $Y,Z$, a stronger hypothesis than $Y=Z$ as numbers. They do not assume that there is only one double five.

**A local consequence independent of this test.** Any event $i$ of a ten with degrees $(5,5)$ forces at least seven four-cycles between the other two contexts when all degrees are at least three. In fact let $U,V$ be its five neighbors in the opposite ten $B$ and the eleven $C$ respectively. Triangle freedom forbids every edge between $U,V$. The five members of $U$ have at least 15 incidences with $C\setminus V$, which has six positions. By convexity the sum of pairwise intersections of their lists is at least $3\binom32+3\binom22=12$. Among ten unordered pairs this gives at least two four-cycles, since $\binom m2\ge m-1$ for every nonnegative integer $m$. In the reverse direction $V$ has at least 15 incidences in the five positions $B\setminus U$. The same argument gives at least $5\binom32-10=5$ four-cycles there. These two collections are disjoint. The count is for the actual pair of contexts opposite $i$ before averaging over the two tens.

## A five from a ten to the eleven is compulsory

**Proved.** Every maximal triangle-free extension at $(10,10,11)$ whose directed degrees are in $[3,5]$ has
$$
Y\ge 1,\qquad Z\ge 1 .
$$
Up to this step the remaining cases are $YZ$ and $XYZ$. The [next exclusion](#a-five-must-also-start-in-the-eleven) leaves only $XYZ$. The two required directions start in the tens. The statement does not specify which ten or assert that both tens contain a five.

**Proof.** [The first five certificates](#a-five-between-the-tens-and-another-direction-involving-the-eleven) yield $Z\ge1$ and $X+Y\ge1$. If $Y=0$ we are in case $XZ$. In this case [one integer file](joint_five_XZ.json.gz) excludes all positive counts $X,Z$, with no condition fixing either total or the number of contacts. Use the same field and probability hypotheses as above.

The model has 32,401 coordinates, 8,526 equations, 52,175 scalar inequalities and 6,919 Gram blocks. Use the following commands for the [original](joint_five_check.py) and [independent](audit_five.py) arithmetic.

```sh
python3 -B -S joint_five_check.py XZ --localize --cycles --triples --paths --frames --conditional --coverage --packing --intervals
python3 -B -S audit_five.py XZ --localize --cycles --triples --paths --frames --conditional --coverage --packing --compare
```

With $D=2^{50}$ the two implementations agree on all residual coefficients, all interval endpoints and the bound
$$
\begin{aligned}
0\le D\left(b+\sum_j r_j x_j\right)
&\le -109528797903901978878710651766324592640\\
&\quad+6330937394057297891844857919683975040\\
&=-103197860509844680986865793846640617600<0.
\end{aligned}
$$
This is the first of these certificates to use the conditional, coverage and packing groups. It uses neither the common-neighbor inequalities requiring a maximum of four between the tens nor the optional transfer group. For numerical generation use the first command with `joint_five_solve.py` instead of `joint_five_check.py`, omit `-S` and add `--lean --out XZ.json.gz`. The improved numerical shift was about $9.75\cdot10^{-6}$. The preliminary model without the new constraints had failed the integer check.

## Two distinct events must reach five

**Proved.** Under the same $[3,5]$ hypothesis there are at least two distinct events attaining five. At least one of them has its other degree three or four. Indeed we now have $Y\ge 1$ and $Z\ge 1$. If $X>0$, any event counted by $X$ is distinct from those counted by $Y,Z$ and has only one five by strict expansion. If $X=0$, the only way to avoid a single five is the [coincidence test YZ55](#can-one-event-supply-both-required-fives). Excluding this test forces a member of one of $Y,Z$ outside the other. The other family is nonempty, giving a second event.

The [YZ55 certificate](joint_five_YZ55.json.gz) has 18,397 variables, 6,032 equations, 29,006 scalar inequalities and 3,789 Gram blocks. Use

```sh
python3 -B -S joint_five_check.py YZ55 --localize --cycles --triples --paths --frames --conditional --intervals
python3 -B -S audit_five.py YZ55 --localize --cycles --triples --paths --frames --conditional --compare
```

With $D=2^{50}$ the exact contradiction is
$$
\begin{aligned}
0\le D\left(b+\sum_j r_j x_j\right)
&\le -47249142361317900299633847364914851610624\\
&\quad+133112066770407295984796484811426618916\\
&=-47116030294547493003649050880103424991708<0.
\end{aligned}
$$
The second arithmetic check agreed on every coefficient and endpoint. The absolute bound ten alone fails on this file, as on $XZ$. The numerical proposal used `--lean` and the displayed model flags, with shift about $0.004197$. No assumed number of double fives or forced four-cycle count is used. This subcase does not remove all of $YZ$.

## The two events can be chosen in the tens

**Proved.** Let $U$ be the set of events in the tens seeing five events in the opposite ten and $V$ the set seeing five in the eleven. For a maximal triangle-free extension of a positive $(10,10,11)$ realization over either field in any dimension, with all directed degrees in $[3,5]$, we have
$$
 |U|\ge1,\qquad |V|\ge1,\qquad |U\mathbin{\triangle}V|\ge1 .
$$
Thus there are **distinct** $u\in U,v\in V$ with at least one of the two having its other degree three or four. They may lie in the same ten. This does not imply $|U|\ne|V|$, exclude other double fives or restrict the number of fives in the eleven. If the eleven also has a five, at least three events in total attain five.

**Proof.** The [six directional tests](#a-five-from-a-ten-to-the-eleven-is-compulsory) give the first two inequalities. If $U=V$ then all fives in the tens are double fives. With $X=0$, [YZ55](#two-distinct-events-must-reach-five) excludes this possibility. With $X>0$ the [XYZ55 certificate](joint_five_XYZ55.json.gz) excludes it using all 1,171 allowed ordered pair profiles for this subcase. If $U\setminus V$ is nonempty, choose $u$ there and any $v\in V$. Otherwise choose $v\in V\setminus U$ and any $u\in U$.

There are 26,509 variables, 7,469 equations, 42,179 nonnegative forms and 5,362 Gram blocks in the last test. Run

```sh
python3 -B -S joint_five_check.py XYZ55 --localize --cycles --triples --paths --frames --conditional --intervals
python3 -B -S audit_five.py XYZ55 --localize --cycles --triples --paths --frames --conditional --compare
```

With $D=2^{50}$ the two arithmetic checks agree on every residual coefficient, every interval endpoint and the estimate
$$
\begin{aligned}
0\le D\left(b+\sum_j r_jx_j\right)
&\le -38725190707493826077361223488339710050304\\
&\quad+117015884522458769571710078938077836310\\
&=-38608174822971367307789513409401632213994<0 .
\end{aligned}
$$
The numerical proposal used `--lean` and the displayed verification flags, with shift about $0.003440$. The absolute bound ten alone fails on this file. Both tests of coincident sets allow every positive multiplicity. Neither uses the new list variance rows or fixes the contact totals.

## A five must also start in the eleven

**Proved by an integer certificate.** At $(10,10,11)$ in the $[3,5]$
regime defined above, $X,Y,Z$ must **all** occur. In particular at
least three distinct events attain five. This holds for positive real
or complex realizations in any dimension.

The earlier directional tests force $Y,Z>0$. If $X=0$, the case is
exactly $YZ$. Take the 1,856 ordered profiles from the [independently
checked catalogue](JOINT_INDEX.md). Keep all positive counts for
$Y,Z$ and all contact totals. Apply the same [count products](#products-before-averaging)
and [conditional tests](JOINT_FIVE_MARKS.md), now also imposing
[variance over the roots and its degree split](JOINT_LIST_VARIANCE.md).
The two tests come from squared norms and use the actual lists of the
extension, even if some allowed overlaps vanish.

The [YZ certificate](joint_five_YZ.json.gz) has 39,273 coordinates
including the constant, 9,369 equations, 60,797 nonnegative forms and
7,522 PSD blocks in its verification model. The weighted sum is
nonnegative by the equations, nonnegative multipliers and integer Gram
factors. With $D=2^{50}$, four rounds of outward interval bounds give
$$
\begin{aligned}
0\le D\left(b+\sum_j r_jx_j\right)
&\le -708027949093065864406323213295580084174848\\
&\quad+529646190837886313506032132613693919102552\\
&=-178381758255179550900291080681886165072296<0 .
\end{aligned}
$$
This excludes $YZ$. The two arithmetic implementations agreed on every
residual coefficient and interval endpoint, with no forced zeros.
They share a model generator. The independent [coefficient audit](JOINT_LIST_VARIANCE.md#coefficient-audit-of-the-two-open-directions)
covers the two new variance families.

```sh
python3 -B -S joint_five_check.py YZ --localize --cycles --triples --paths --frames \
    --conditional --variance --strata --intervals
python3 -B -S audit_five.py YZ --localize --cycles --triples --paths --frames \
    --conditional --variance --strata --compare
```

By [the distinct events result](#the-two-events-can-be-chosen-in-the-tens),
two different events in the tens can supply $Y$ and $Z$, with at least
one a single five. The required event in the eleven supplies a third
and cannot have two fives. There are **at least 100 edges in the
extension**. Count $5+9\cdot3=32$ between the tens from the side
supplying $Z$. Count at least $5+10\cdot3=35$ from the eleven
to one ten and at least $11\cdot3=33$ to the other. The edge count
includes any allowed zero overlaps.

This leaves $XYZ$ in this degree range at this stage of the proof.
The [last step](#exclusion-of-degrees-three-through-five) treats it
without assuming anything about coincident sets in the tens.

## The ordinary variance test suffices for YZ

The [second YZ certificate](joint_five_YZ_variance.json.gz) gives the
same exclusion without `--strata`. Of the new list tests it requires
only the two ordinary six-column variance Grams and their scalar rows.
It keeps the earlier incidence, path, frame and conditional conditions.
No small mean, list frame or balance test enters either YZ proof.
The simpler model has 60,795 nonnegative forms and 7,520 Gram blocks.

```sh
python3 -B -S joint_five_check.py YZ --localize --cycles --triples --paths --frames \
    --conditional --variance --intervals --file joint_five_YZ_variance.json.gz
python3 -B -S audit_five.py YZ --localize --cycles --triples --paths --frames \
    --conditional --variance --compare --file joint_five_YZ_variance.json.gz
```

Again with $D=2^{50}$ the two arithmetic checks agree on every residual
coefficient, every interval endpoint and the estimate
$$
\begin{aligned}
0\le D\left(b+\sum_j r_jx_j\right)
&\le -709251119620980322354781006927021379420160\\
&\quad+701548339366402089921250356418645769495778\\
&=-7702780254578232433530650508375609924382<0 .
\end{aligned}
$$

### How the reduction was found

The [mixed-product ranks](JOINT_LIST_COUPLING.md) suggested looking
at the dual entries pairing the two lists with degree classes. They
were almost constant over classes for a given list and target. Let
$M$ be the sum of variance multipliers at one root size, represented in
the larger basis by summing the split transfers to recover the ordinary
columns. Include the degree-dependent scalar multiplier as a rank-one
matrix. Keep the ordinary scalar multiplier on its own row.

Partition $M$ after the two lists. Write $B$ for the first two rows and
$H$ for their leading two-by-two minor. The part $B^\top H^{-1}B$ is
positive, and the remainder is positive with zero list rows by the Schur
complement. Both numerical $H$ here were invertible. Project the first
part onto the ordinary six columns, averaging the coefficients within
each transfer target. The remaining matrix uses only the double
transfers and degree-specific single transfers. At each root degree
take its principal block on the two double transfers and the two
applicable single transfers. These four columns already occur in the
[exterior incidence Gram](JOINT_INCIDENCE.md#projected-incidence).
Include the root size squared and exchange the target columns when the
stored order is reversed.

These operations only propose multipliers. The projection loses terms,
and changes of basis may use equations. Fit equation multipliers by least
squares, use the [coordinate fit](#faster-fitting-by-coordinate-updates)
and round. The final replay builds the smaller model directly. It needs
neither the numerical decomposition nor the larger certificate. This
proves sufficiency for this case. It does not show that the split is
redundant in general, or that ordinary variance is necessary.

## Faster fitting by coordinate updates

The optional `--quick` flag in [the proposal script](joint_five_solve.py)
uses [a coordinate method](joint_five_quick.py) for the residual fit.
It compiles [a small C++17 helper](joint_five_quick.cpp) in a temporary
directory. The standard library integer checker is unchanged.

Let $r$ be the residual after projecting the input multipliers onto the
positive cones. Stack the available equations, nonnegative rows, Gram
diagonals and squared norms of selected two-column combinations in $A$.
The target for the multiplier changes $y$ is
$$
\min_y\ \max_{x\text{ in the interval box}} (r+A^\top y)^\top x .
$$
Equation multipliers are unrestricted. A scalar multiplier may decrease
only down to zero. Corrections by new squared norms must be nonnegative.
For the search, subtract a penalty
$\sum_j (x_j-x_j^0)^2/(2h_j)$ on nonconstant coordinates. The maximizing
point is obtained by clipping $x^0_j+h_j(r+A^\top y)_j$ to its interval,
with $x_0=1$. The derivative for a multiplier is its row evaluated there.
Increase the $h_j$ over several passes, keeping the best **unpenalized**
box estimate. Only the integer reconstruction can establish an exclusion.

As a control, reusing a numerical proposal for $Z$ alone with the
[existing flags](#numerical-proposal-and-integer-check) and `--quick`
gave a second successful rounding. After independent interval replay
the upper bound was $-2326510269577940890982688906471810609$
in the checker's integer units. The published $Z$ certificate remains
the reference. This test exercises the fitting algorithm on a known
case and adds no assumptions or cases to the proof.

## Keeping a time-limited iterate

For a bounded run pass `--sdp-seconds N --save-only --save FILE.npz` to
[joint_five_solve.py](joint_five_solve.py), together with the desired model
and proposal flags. Clarabel can return a `MaxTime` iterate which is still
useful for diagnostics. Keep the log for its status and residuals. Use
`--load FILE.npz` with the **same model flags** to try a fit later.

This limit covers the solver. Allow time for model assembly, the end of
an iteration and writing the result. A separate fitting run or verification
has its own cost. A time-limited point is a numerical proposal only.

## Exclusion of degrees three through five

**Theorem.** For a positive $(10,10,11)$ GHZ realization over either
field in any dimension, **every** maximal triangle-free extension
has an event with at most two or at least six neighbors in some
one other context.

Here the graph starts with the nonzero overlaps between contexts.
One may add cross edges of zero overlap until every missing cross
edge has a common neighbor. All degrees in the theorem refer to the
resulting extension. The [pair domain](JOINT_INDEX.md#profile-coverage-before-the-first-row)
uses the [30-event exclusion](../audit30/README.md) and the minimum
context size ten to rule out mergers.

**Proof.** Fix such an extension and assume every directed degree is in
$[3,5]$. Record which of $X,Y,Z$ are positive. There are exactly eight
possibilities for this subset, including the empty set. Their direct
certificates are
[34](joint_five_34.json.gz), [X](joint_five_X.json.gz),
[Y](joint_five_Y.json.gz), [Z](joint_five_Z.json.gz),
[XY](joint_five_XY.json.gz), [XZ](joint_five_XZ.json.gz),
[YZ](joint_five_YZ.json.gz) and [XYZ](joint_five_XYZ.json.gz).
The first seven were checked above. The two auxiliary tests with
suffix `55` and the earlier chain for degrees three and four are
unnecessary for this argument.

For the last case keep all 2,420 ordered pair profiles and impose
$X,Y,Z\ge 1$ with the [marked products](#products-before-averaging)
and [weighted root tests](JOINT_FIVE_MARKS.md). Leave the counts and
all edge totals free. A double five in a ten contributes to both $Y$
and $Z$. The sets counted by $Y$ and $Z$ may overlap arbitrarily
subject to the model. The only new list test relative to the
[earlier XYZ proposal](ROUND14.md#next-decision) is
[ordinary variance](JOINT_LIST_VARIANCE.md), with one six-column Gram
and one squared norm per root size. Both matrices and both scalar rows
have nonzero multipliers. There is no degree-resolved variance test.

From this directory, run the following with assertions enabled.

```sh
python3 -B -S joint_five_check.py XYZ --localize --cycles --triples --paths --frames \
    --conditional --variance --intervals
python3 -B -S audit_five.py XYZ --localize --cycles --triples --paths --frames \
    --conditional --variance --compare
```

The verification model has 50,410 coordinates including the constant,
11,117 equations, 79,035 nonnegative forms and 9,731 Gram blocks.
With $D=2^{50}$, [four outward interval sweeps](#optional-interval-arithmetic)
and the integer factors give
$$
\begin{aligned}
0\le D\left(b+\sum_j r_j x_j\right)
&\le -109975708147604215169373479740823830528\\
&\quad+10788176303845626656174418681487966339\\
&=-99187531843758588513199061059335864189<0 .
\end{aligned}
$$
This contradicts nonnegativity in the final case. The separate
[arithmetic replay](AUDIT_FIVE.md) agrees on every residual
coefficient, every interval endpoint and the final bound. Both checks
use the same model generator. See the [condition index](JOINT_INDEX.md)
for the hypotheses and sources of the rows.

**Corollary.** If the extension has minimum directed degree three or
more, let $d(x)$ be the larger degree of event $x$. Then
$$
1\le\sum_x(d(x)-5)_+\le 4 .
$$
The lower bound follows from the theorem. The
[upper bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)
also shows that only a ten pointing towards the eleven can reach seven
and no event can exceed seven. For $e=\#\{x:d(x)\ge6\}$ and
$f=\#\{x:d(x)\ge7\}$ this sum is $e+f$. Thus the theorem removes
$(0,0)$ from the [nine-count split](CHECKPOINT31.md#original-nine-case-proposal).
The other eight count pairs and the regime with a degree one or two
remain open.

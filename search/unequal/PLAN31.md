# Plan after round 12

**Outcome on 29 December 2026.** [Round 14](ROUND14.md) excludes $YZ$ even with just ordinary list variance added to the earlier joint model. [Round 13](ROUND13.md) had already excluded six other directional patterns. In the $[3,5]$ regime only $XYZ$ remains.

**The next question is whether every maximal extension at $(10,10,11)$ must have a degree outside $[3,5]$.** This is case $(0,0)$ of the [nine-count split](joint_excess.py). Pause the other eight cases. Even excluding all nine would only force a degree one or two. The [checkpoint](CHECKPOINT31.md) records the current results. The bounds remain $31\le n_{\min}\le33$ and $d_{\min}=20$.

## What changes the priorities

Opus tested [our checkpoint](https://github.com/ManekiMeow/threecontext/tree/be3d0e3d/search/unequal) in [round 12](https://github.com/ManekiMeow/threecontext/tree/a98fb61ab30323de07d14a5ecfafada097ea5f83/search/minimality_work/round12). These are the [reported numerical values](https://github.com/ManekiMeow/threecontext/blob/a98fb61ab30323de07d14a5ecfafada097ea5f83/search/minimality_work/round12/runs.txt). Every run below ended with `AlmostSolved`. The shift measures how much the solver relaxed the inequalities and Gram blocks. It establishes neither an integer contradiction nor a realizable graph.

| Degrees and restriction | Shift | Dual residual | Use |
|---|---:|---:|---|
| 3–4 | $8.73\cdot10^{-5}$ | $10^{-6}$ | Benchmark for a single certificate |
| 3–5, fives only from the eleven | $1.49\cdot10^{-4}$ | $2\cdot10^{-6}$ | First new proof attempt |
| 3–5, fives only from a ten to the eleven | $3.20\cdot10^{-5}$ | $9\cdot10^{-6}$ | Second attempt |
| 3–5, fives only between tens | $1.51\cdot10^{-5}$ | $8\cdot10^{-6}$ | Test exact counts early |
| 3–5, every event has smaller degree three | $5.60\cdot10^{-6}$ | $2\cdot10^{-6}$ | Restricted diagnostic only |
| 2–4, twos only from the eleven | $2.21\cdot10^{-6}$ | $3\cdot10^{-6}$ | Leave open |

The two numerical points with fives only between tens and with smaller degree three throughout have about 33 contacts between the tens. Their respective sign defects are about 450 and 442. Both lie well inside the contact bounds of 30–46 and far above the defect floor of 192. Pause further work on bounds for the tens alone. The smaller-degree-three test forbids even $(4,4)$ events and leaves the general mixed case untested.

## Proof work that can proceed now

1. Keep the [eight-certificate proof](JOINT_SHORT.md) as the reference. Try one independent test of the whole 3–4 regime using the round 12 baseline without assuming any intermediate conclusion of that proof. The first attempt at rounding left an error bound of 3.1 against a unit constant. Propagate provable zeros **before** rounding, including zero diagonals forcing entire Gram rows to vanish. Adapt [the exact zero and interval checks](https://github.com/ManekiMeow/threecontext/blob/a98fb61ab30323de07d14a5ecfafada097ea5f83/search/ten_ten_ten/checkE.py) to unequal sizes. Reconstruct each elimination in the verifier. Replace the eight tests only if a single certificate has a strictly negative upper bound after paying for all residuals.
2. Build a list of the conditions used by each certificate, including conditions used for prescreening, eliminations and coordinate bounds. Record the source function, hypotheses, multiplicities and proof link for each family. For every inequality identify the nonnegative expression. For every Gram block identify its vectors and averaging weights. Require coverage of every used row, following [the thirty-event proof index](https://github.com/ManekiMeow/threecontext/blob/a98fb61ab30323de07d14a5ecfafada097ea5f83/search/ten_ten_ten/lines.txt). Re-derive the new conditions independently and compare coefficients. Existing replays independently check the arithmetic on shared model rows.
3. Check applicable identities on H33 and its splits, with artificial degree restrictions and minimality disabled. Check the branch logic separately with exact integer populations, including $(5,5)$ and exchange of the tens.

## The seven degree-five cases

Restrict all degrees to 3–5. In a maximal triangle-free extension let $A,B$ be the tens and $C$ the eleven. The [3–4 exclusion](JOINT_SHORT.md) disposes of the case with no five. Count **events** in each family.

| Symbol | An event counted by this family |
|---|---|
| $X$ | A member of $C$ seeing five members of at least one ten |
| $Y$ | A member of $A$ or $B$ seeing five members of $C$ |
| $Z$ | A member of $A$ or $B$ seeing five members of the opposite ten |

Run $X$, $Y$, $Z$ alone in that order. Then test $XY$, $XZ$, $YZ$, $XYZ$. Require every named family to occur and forbid all others. A $(5,5)$ event in $C$ counts once in $X$. A $(5,5)$ event in a ten counts once each in $Y$ and $Z$. Preserve both orders of the tens. Use the [basic common-neighbor inequalities](JOINT_SQUARES.md) only when $Z$ is absent. Do not import conclusions conditional on having degrees 3–4 throughout.

[Round 12's builder](https://github.com/ManekiMeow/threecontext/blob/a98fb61ab30323de07d14a5ecfafada097ea5f83/search/minimality_work/round12/store.py) already multiplied the count of events with any five by every class count and mass and used consecutive-integer inequalities. In the single-family cases this already tests the correct count. Keep those rows and add the following tests.

* For **each** active count $N$ require $N-1\ge0$ multiplied by every class count $n_i$, scaled mass $t_i=10\sum_{x\in i}p_x$, and deficit $10n_i-9t_i$. The deficit is nonnegative by $p_x\le1/9$. Its product is also available in the [population Gram](joint_population.py), even for a single family. For distinct active families include $(N-1)(N'-1)\ge0$. Use $(N-k)(N-k-1)\ge0$ across the possible integer range. Form products before averaging.
* If unresolved, fix an exact count $N=m$ and multiply that equality by the same marks. Test plausible small counts first, recording the remaining range explicitly. A complete exclusion must account for every possible count. Keep the restricted models separate since the full 3–5 factorization was estimated above 11 GB.
* For $Z$ active, use 33 contacts as a diagnostic branch. Let $n_k$ count events in one ten with degree $k$ toward the other ten. Counting the 33 contacts on either side gives $n_4+2n_5=33-30=3$. Hence $(n_3,n_4,n_5)$ is $(7,3,0)$ or $(8,1,1)$. The only positive $Z$ counts here are **one and two**. Fix them separately, allowing either ten to contain a sole five. Other edge totals stay open until tested or excluded.

## Stopping rule

If the directional and exact-count tests leave $(0,0)$ unresolved, record the strongest exact partial statement and stop the expansion to higher degrees. Resume only with a new condition that demonstrably cuts a surviving relaxation point while preserving applicable positive controls.

One candidate is to require three events in the same context, including a degree-five event, to admit a common distribution of neighbor sets in **both** opposite contexts. For each target keep counts in all eight membership patterns of the three lists. Projecting away any mark must reproduce the corresponding pair statistics with the correct sampling multiplicity. For a test restricted to triples containing a five, an unmarked pair may have only some third partners eligible. Count those completions explicitly or use an upper bound. Check whether the candidate cuts a reproduced round 12 point before adding a full family of new variables.

The cases with degree one or two need their own argument. Draft the established results now. Any stronger event lower bound requires separate exact coverage of the remaining regimes.

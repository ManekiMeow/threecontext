# Check of Theorem 1.19

Theorem 1.19 of [`RESULTS.md`](../../RESULTS.md) concerns contexts of 10, 10 and 11 events: in every maximal triangle-free
completion of a paradox, some event has at most two or at least six neighbours in one of the other contexts. The proof is in
[`../unequal/JOINT_FIVE.md`](../unequal/JOINT_FIVE.md). This folder holds the check of that proof.

**Result (29 December 2026): the theorem stands. No error and no gap was found.** The proof and the check are both the work of
AI systems. No person has refereed them.

## What was checked

* **Arithmetic.** Three programs confirm that every certificate gives a contradiction: the two programs in
  [`../unequal/`](../unequal/README.md) (`joint_five_check.py`, `audit_five.py`) and [`arithmetic.py`](arithmetic.py) here.
  The bounds of all variables follow from the conditions themselves.
* **Conditions and constants.** Five readers derived every condition and every constant again, each with own proofs, programs
  and certificates. Of 67 facts, 65 hold as used. The other two concern events with at most two neighbours or lists that
  cannot occur here, so the theorem does not use them.
* **The program that writes the conditions.** The certificates use 297 places in the code that produce a condition.
  * 283 of them occur in the largest case. 280 were compared with values computed directly from the definitions, on graphs
    with fives in all three directions. The largest deviation is 6e-9. The other three are elementary bounds, checked by
    reading.
  * 14 occur in other cases only. One is proved in [`rest`](reports/rest.md) (R1) and eleven in
    [`confirm`](reports/confirm.md) (section 2.2). The last two are lines 117 and 121 of `joint_list_variance.py`, used only
    by the certificate `joint_five_YZ.json.gz`. They were checked after the reports were written, by
    [`programs/variance/lines117_121.py`](programs/variance/lines117_121.py). A second certificate for the same case,
    `joint_five_YZ_variance.json.gz`, does not need them.
* **Attempts to refute.** A sixth reader attacked the facts with other methods, and tested the conditions on a new exact
  example with contexts of 10, 12 and 14 events. Nothing contradicts a fact.

## Reports

The readers' own texts. Only file names and one remark about a program were adapted.

* [`expansion`](reports/expansion.md): which neighbour lists are possible, pairs of events with nearly equal lists.
* [`tens`](reports/tens.md): the smallest probability of an event, and two contexts of ten events.
* [`caps`](reports/caps.md): the largest probability of an event with given neighbour numbers.
* [`spectral`](reports/spectral.md): bounds for the three projections.
* [`rest`](reports/rest.md): the remaining conditions, the eight cases, and the comparison with direct values.
* [`confirm`](reports/confirm.md): the sixth reader.

## What a referee still has to check

1. All three arithmetic programs take the conditions from the same generator (about twenty modules in `../unequal/`). There is
   no second, independent generator.
2. Twelve of the 2420 types of pairs occur in none of the test graphs
   ([`missing_profiles.json`](programs/rows/missing_profiles.json)).
   **Follow-up on the research branch.** A [graph argument](../unequal/PROFILE_COVERAGE.md)
   excludes all twelve. The [coverage check](../unequal/check_profile_coverage.py) confirms that every
   other ordered profile occurs in the sample. This resolves point 2 at the level of graph profiles.
   Point 1 remains open.
3. Two computer enumerations were confirmed only by numerical tests of their conclusion: the exceptional pairs behind the
   smallest probability, and the 2398 matrices for 48 edges between the tens.
   **Follow-up on the research branch.** The [short determinant argument](../unequal/AUDIT_HIGH_CONTACTS.md)
   gives the required 47-contact cap directly under the degree restrictions, with
   [rational checks](../unequal/audit_high_contacts.py). The [new probability argument](../unequal/AUDIT_HIGH_FLOOR.md)
   reconstructs the sign matrices independently and gives the stronger omitted mass bound $3/100$.
   The [comparison](../unequal/audit_high_floor.py) finds no missing pairs in the earlier lists for
   costs three through six. These arguments give independent routes to both inputs of point 3.
4. Some small exact certificates have no numerical cross-check, because no example satisfies their assumptions.
5. The proof uses the exclusion of contexts (10,10,10) (Theorem 1.16), which is itself computer-assisted.

The theorem does not exclude (10,10,11). Events with at most two or at least six neighbours remain.

## Programs

`python3 arithmetic.py CASE` checks one certificate, with CASE = 34, X, Y, Z, XY, XZ, YZ, YZv or XYZ. Logs are in `logs/`.

[`programs/run_all.sh`](programs/run_all.sh) runs all proofs and comparisons of the readers, four at a time, in about half an
hour. [`programs/jobs.txt`](programs/jobs.txt) lists every command with its directory and its log. In the run of 29 December
2026 from this folder every command ended without an error. Needed: Python 3 with numpy, scipy, networkx and cvxpy, and
a C++ compiler.

* `programs/rows/` compares the conditions with direct values. The result line by line is
  [`table_full.txt`](programs/rows/table_full.txt).
* The sixth reader's numerical attacks depend on the time they are given, so they are listed separately, in
  [`programs/confirm/attacks.txt`](programs/confirm/attacks.txt).

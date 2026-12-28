# critic1: second reading of the reports "base", "angles" and "energies"

**Result.** All 71 code lines of the three reports are valid: 25 + 25 + 21 lines, @@TOTAL@@ rows of the stored model. I found no wrong row and no gap in a proof. The defects I found are defects of the texts (section 6); none touches the theorem.

**How.** For every line I read the code, wrote down a statement of my own, compared it with the report, and compared its value with the stored rows. My scripts take from the bench only the contexts, the adjacency and the inner products of the thirty
f_i; vectors, projections, S = 2F - 3 - 3 psi psi*, averages and traces are my own (own.py). The configurations are formal ones with complex F, so a wrong conjugation or an identity that holds for real vectors only would show up.

Notation as in the reports: t = 10p, delta = 1-9p, u = P_Y g_i, v = P_Z g_i, z = P_Z u, w = P_Y v, q = |u|^2, q' = |v|^2, m and m' the sums of t over the two neighbourhoods, J = psi psi*, (a,b) numerator and denominator of the cap of the class.

Three doubts of the task have a general answer. (1) No average is ever divided by the size of a class: the weights are 1/60, 1/540, 1/600 or the fixed number of tuples in model.py, so an empty class gives 0 >= 0. (2) All sums run over ordered pairs. Where one row or one variable stands for both orders, or the class is (k,k),
a factor 2 or 1/2 appears (the halved variables of d19, pencil:102, fastcancel:55 for equal classes, d19:70/71/73, variance19:48/49, curvature:69/71). I followed each of them; they are right. (3) The identities hold for every formal configuration. For a genuine realization only the following signs are needed: delta >= 0, the caps, p_i+p_j >= 1/9 in a context, 1-q-q' >= 0, |<g_j|P|g_i>| <= 1/2 for
orthogonal g_i, g_j, 9p_i+p_j <= 1, F <= 41/20 off psi, Q <= 81/4, the sum of squares behind curvature:49, at most two edges among three events (d19:73), and the positivity of Gram matrices. Section 5 says where each is proved.

## 1. The lines

The number in parentheses is the number of rows.

@@LINES@@
## 2. The lines I trusted least, and what I did with them

1. **pair_charge:50** (88 blocks; the entries come from edges, reversed edges and non-neighbours by separate formulas). I computed 100 E_d of the sum over j in N of [ delta_j <x|1-J|y> - <x|Sg_j><Sg_j|y> ], x, y in {g-u-v, u, v}, with S applied as an operator, for N = N_Y(i) and for its complement.
   528 comparisons on 6 graphs, 342 of them nonzero, largest deviation 4e-13. If 9 is replaced by 10 in delta or 3J by 2J in S, every nonzero row reports it.
2. **twice_split:29** (68 blocks). Own nine vectors, own groups of partners, the three versions (partner in A, B, C): leading part and all columns agree to 2e-16 on 5 graphs, and again on the 151 graphs of section 3. A wrong grouping is reported.
3. **link:191, exchange:107, 109, 116** (counting of coincidences). Own averages over up to four events: all 492 rows vanish to 2e-15 with nonzero terms. The rows of exchange:91, 93, 96 equal my direct averages (362 rows, two graphs).
4. **through_cell:267** (factors 9/10 and k-1, k, 10-k). I counted the triples (i,z,j) twice with separate code. The two counts agree (336 cases on two graphs) and both sides are found separately in the rows.
5. **fastcancel:55** (28 rows). Own double loop over i != j for a < b and a = b and both signs. The identity det G - 2(Z-Y) = sum |x_y s_y' + x_y' s_y|^2 is exact at 300 random complex rational points. A search that tries to make 9W - 2(Z-Y) negative stops at values between 7e-12 and 7e-9, so the inequality is sharp and holds.
6. **curvature:49, 69, 71.** 49: the sum of squares is an identity at 200 random rational points, its constant is 15.98949 < 16. 69 and 71: compared with traces of 30x30 matrices; 71 is 10 [tr F H^2 - sum_X tr(P_X H)^2].
7. **d19:48** (refined caps). Tangent planes recomputed with fractions: caps 25/27, 40/39, 28/27, 40/39; slopes 7/48, 27/169, 11/75, 20/169; derivatives in y 7/48, 7/169, 0, -7/169, each with the sign that the corner of the rectangle needs. The code takes j from the context with two neighbours, as it must.
8. **coupled:145 and Q:159** (spectral input). The block is 200 <x|2.1(1-J)+3J-F|y> on g, u, v, evaluated as an operator. The two bounds were re-derived step by step (section 5).

## 3. What the tests can see

- **Lines whose rows belong to one pair type** (d19:43, 48, 51, 52; coupled:96, 108, 110, 112, 114; curvature:46, 47, 49, 62). 4,916 of the 4,924 types were compared: 4,101 on 84 graphs, 489 more on 217 stored graphs, 326 planted into graphs made for them. The largest relative deviation is 2e-13, that is rounding.
  The other 8 types cannot occur (section 4). pair_charge:18 and 26: all 636 edge types compared, no deviation.
- **Lines that sum over a class or over everything** (34 lines, among them twice_split and pair_charge): 151 graphs, 398,338 comparisons, 145,842 of them nonzero, largest deviation 7e-13. Every row was reached except those of the class (1,2) (section 4).
- **base, lines with one row per pair type and the partner sums:** 20 graphs, 2,617 types, 2,666,944 comparisons, 204,969 nonzero, largest deviation 5e-15. My own test does not reach the other types. For those I read the exact comparison check_forms.py of the base referee and ran it once more: 134,368 rows, 0 different.
- **Mutations.** In each of 64 lines one coefficient of one row was changed by one unit: all 64 changes are reported (mutate.py). For exchange:107, 109, 116 and link:191, 40 random changes each on two graphs, all reported (t_exch.py).

## 4. What no graph test reaches, and why it does not matter

**The class (1,2), (2,1) is empty.** Let N_Y(i) = {y}, N_Z(i) = {c1,c2}. By maximality every other event of Z has a common neighbour with i in Y, which is y; so N_Z(y) = Z minus {c1,c2}. y has a second neighbour a in X, otherwise i and y are each other's single neighbour.
N_Z(a) is disjoint from N_Z(y) (triangle), so it lies in {c1,c2}. X has at most one event with a single neighbour, and i is one, so N_Z(a) = {c1,c2} and a has a second neighbour b in Y, b not y. b is not adjacent to i, so b and i have a common neighbour in Z, c1 or c2; with a it forms a triangle. Contradiction.
All rows of this class read 0 >= 0 for a genuine realization. (energies/REPORT.md, section 5, has another proof with the strict expansion; the one here needs only maximality and the facts on single neighbours.)

**Eight pair types cannot occur:** i in A, j in B not adjacent, j adjacent to the nine other events of A, one common neighbour c in C and no other neighbour of i or j in C; i has k = 2,...,9 neighbours in B. No event of A except i is adjacent to c (triangle with j), and c is the only neighbour of i in C: i and c are each other's single neighbour.
Four more types (i, j in one context, disjoint neighbourhoods of sizes (a,10-a) and (10-a,a), a = 2,...,5) are excluded by the strict expansion. They can be realized formally, and their rows agree (t_split.py). A list of types that is too long only weakens the model.

## 5. What is taken over, and where it is proved

| input | used in | proved in | my check |
|---|---|---|---|
| p <= 1/9; 4 abs(E g_i)^2 = 1-9p_i | all | facts, section 1 | derived again |
| not adjacent implies orthogonal; facts hold for the completed graph | all | facts, section 4 | read, correct |
| two events of a context have different neighbourhoods | type list | facts, section 5, with section 2 (b2) | derived again |
| caps and refined caps | d19, variance19, coupled:96, pencil:90, 94 | facts, section 6; angles (C); energies, Lemma 5 | derived again, table compared with the code |
| s events have at least s neighbours | type list (base, Lemma 2) | facts, section 7 for s = 1, 9, 10 and section 10 for 2 <= s <= 8 | derived again; all numbers of section 10 recomputed exactly (expansion.py), the 9x9 matrix included |
| events with a single neighbour: p <= 1/25, at most one per context, never mutual | type list, caps | facts, sections 8 and 11 | derived again |
| maximality | type list | facts, section 11 | derived again |
| 9p_i+p_j <= 1 | pair_block:112 | facts, section 9 (j); direct proof in base | derived again |
| Q <= 81/4 and F <= 41/20 off psi | coupled:Q:159, coupled:145 | incidence, section 5 | derived again, steps 0 to 6; no hypothesis on the dimension |
| the list of pair types is complete | all sums over types | base, Lemma 2; types, Theorem 2 | conditions compared with Elem.possible: the same, and all necessary |

The hypotheses agree in every case. The three reports need the weak expansion only (s events have at least s neighbours); the strict one appears once, in the proof in energies that the class (1,2) is empty.

## 6. Defects of the texts (no effect on any row)

1. Placeholders were never filled in: "RESULTS_TABLE" (base/REPORT.md, line 248), "NUMBERS" (angles/REPORT.md, line 237: the whole section on confirmation is missing), "@BENCH@" (energies/REPORT.md, line 256), "@TOTAL@" and "@TABLE@" (incidence/REPORT.md, lines 312 and 323).
   The logs of the three reports exist and show no failure: base/n_rand.log (46 graphs) and n_st2.log (57), base/summary_types.txt, angles/num_*.log (2,014 configurations), energies/bench.log.
2. base/REPORT.md, line 243, gives 134,080 rows. The 25 lines have 134,368.
3. base/REPORT.md, identify:104: for i in A, j in B the statement gives the map T_X^1 <-> T_X^2. The contexts A and B are exchanged too, so the map is T_A^2 <-> T_B^1, T_C^1 <-> T_C^2. The proof below it and the rows have the right one.
4. conditions.txt (all three found by the audit, README.md section 3; I checked them and agree): (a) adjacent_mass: what lies between |N|-1 and |N| is 9 times the mass of N, not its deficit, which lies between 0 and 1. (b) B.8: Q counts pairs of events of different contexts only. (c) "Never used: coupled.py 158-163" is wrong for the row Q <= 81/4 of line 159, which is used.

## 7. Comparison with the independent audit (audit30)

No line has a different statement, constant or hypothesis. Proofs or conventions differ here: curvature:49 (two positive definite 3x3 matrices instead of the sum of squares), fastcancel:55 (another nonnegative decomposition), coupled:145 (the operator 420-200F+180J, the same block),
pair_block:112 (cites the fact, base also proves it directly), d19:73 and variance19:49 (the same argument, written differently). The audit's remarks on conditions.txt that concern my lines are item 4 of section 6.

## 8. Not examined here

That the checker uses exactly the stored rows and that the certificate check is sound (part "checker"); the used lines outside the three reports. evalmodel.py was taken as the definition of the variables.

## 9. Scripts

own.py (vectors, projections, averages), t_pair.py, t_twice.py, t_types.py, t_types_more.py, t_class.py, t_base.py, t_moment.py, t_exch.py, t_eq.py (one per group of lines), t_all.py, t_cover.py, share.py (many graphs), pool.py, rest_types.py, rest_edges.py, t_plant.py, t_plant2.py, t_split.py, unplanted.py (every pair type),
mutate.py (sensitivity), exact.py, expansion.py (fractions), attack55.py (search for a counterexample), find12.py, gen12.py, gen12b.py (search for the class (1,2), none found), cover0.py (rows per line). make_report.py builds this file from report_text.md and lines.txt.

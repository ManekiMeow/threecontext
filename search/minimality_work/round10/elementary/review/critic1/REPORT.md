# critic1: second reading of the reports "base", "angles" and "energies"

**Result.** All 71 code lines of the three reports are valid: 25 + 25 + 21 lines, 172,854 rows of the stored model. I found no wrong row and no gap in a proof. The defects I found are defects of the texts (section 6); none touches the theorem.

**How.** For every line I read the code, wrote down a statement of my own, compared it with the report, and compared its value with the stored rows. My scripts take from the bench only the contexts, the adjacency and the inner products of the thirty
f_i; vectors, projections, S = 2F - 3 - 3 psi psi*, averages and traces are my own (own.py). The configurations are formal ones with complex F, so a wrong conjugation or an identity that holds for real vectors only would show up.

Notation as in the reports: t = 10p, delta = 1-9p, u = P_Y g_i, v = P_Z g_i, z = P_Z u, w = P_Y v, q = |u|^2, q' = |v|^2, m and m' the sums of t over the two neighbourhoods, J = psi psi*, (a,b) numerator and denominator of the cap of the class.

Three doubts of the task have a general answer. (1) No average is ever divided by the size of a class: the weights are 1/60, 1/540, 1/600 or the fixed number of tuples in model.py, so an empty class gives 0 >= 0. (2) All sums run over ordered pairs. Where one row or one variable stands for both orders, or the class is (k,k),
a factor 2 or 1/2 appears (the halved variables of d19, pencil:102, fastcancel:55 for equal classes, d19:70/71/73, variance19:48/49, curvature:69/71). I followed each of them; they are right. (3) The identities hold for every formal configuration. For a genuine realization only the following signs are needed: delta >= 0, the caps, p_i+p_j >= 1/9 in a context, 1-q-q' >= 0, |<g_j|P|g_i>| <= 1/2 for
orthogonal g_i, g_j, 9p_i+p_j <= 1, F <= 41/20 off psi, Q <= 81/4, the sum of squares behind curvature:49, at most two edges among three events (d19:73), and the positivity of Gram matrices. Section 5 says where each is proved.

## 1. The lines

The number in parentheses is the number of rows.

### base: 25 lines, 134,368 rows

- **E model.py:exchange:107** (83). valid: A further event y of the context meets the marked events in exactly one edge-free subset, so the sum over the patterns returns the moment with the same mark. My own four-event moments satisfy all 83 rows (deviation below 2e-15).
- **E model.py:exchange:109** (25). valid: 10 = sum of 10 p_y over the context: the h marked events of that context plus (10-h) times the average over the others. Own moments confirm the factor 10-h in all 25 rows.
- **E model.py:exchange:116** (28). valid: 10 p_k = sum of 10 Re<f_k|f_y> over the neighbours y of k in the context, marked neighbours separately, the others with the factor 10-h; confirmed with own moments (28 rows).
- **E model.py:link:191** (356). valid: Both sides average |T_1|..|T_k| q over all ordered pairs of the kind; members of the same cell that coincide are counted by `seen`, further events carry 10-h. It needs the complete type list (Lemma 2 of the report, correct); own four-event moments: 356 rows vanish to 2e-15.
- **E model.py:profile:159** (19,696). valid: 10 p_i = sum of the products of f_i with the cells adjacent to i (and with f_j if j is an adjacent root), because i is orthogonal to every omitted event. Value 0 on 20 graphs, mutation noticed.
- **G model.py:profile:160** (4,924). valid: Average, with the indicator of the type, of the real Gram matrix of psi, f_i, f_j, f_T, P_T f_i, P_T f_j; the zeros follow from non-adjacency and triangle freeness. Compared entry by entry with my own vectors on 20 graphs (2,617 of the types).
- **I model.py:exchange:91** (34). valid: Frequency of a pattern of at most four events.
- **I model.py:exchange:93** (232). valid: Averages of 10 p_k and of 10(1-9p_k); the lower bound is 0 (Elem.mass replaces the 1/132 of model.py). All 232 rows equal my direct averages.
- **I model.py:exchange:96** (96). valid: Averages of 10|f_k-f_l|^2 and 10|f_k+f_l|^2 for an edge of the pattern; all 96 rows equal my direct averages.
- **I model.py:profile:130** (4,924). valid: Frequency of a pair type.
- **I model.py:profile:131** (9,848). valid: Averages of 10 p_i and 10(1-9p_i) with the indicator of the type.
- **I model.py:profile:132** (9,848). valid: The same for the second root j.
- **I model.py:profile:141** (45,664). valid: Averages of 10 p(T) and of 10 times the sum of 1-9p_y over a cell T; the factor |T| is the size of the cell.
- **I model.py:profile:156** (29,544). valid: The omitted events of a context have the mass 10 - (listed), between 0 and 10/9 times their number 10 - (roots there) - (cells there); also right when none is left (0 <= 0).
- **E projections.py:grouped:171** (308). valid: The Gram matrix of psi, f_i, S_B, S_C, P_C f_i does not depend on whether the partner runs over A or B; index 4 (P_B f_i) is left out for partners in B.
- **E projections.py:grouped:173** (384). valid: psi is the sum of the f_j of a context; for j in A the term j=i is added separately (factor 9), for j in B the factor is 10 and <P_B f_i|f_j>=<f_i|f_j>.
- **E projections.py:identify:104** (3,350). valid: Exchange of i,j and/or of B,C permutes the triples of a type that it fixes, so the averaged entries agree. For cross pairs the sentence in the report names the wrong map (it is T_A^2<->T_B^1, T_C^1<->T_C^2); its proof and the code are right.
- **E projections.py:sum_projections:188** (96). valid: The sum of P_Y f_j over j in A, j != i, is psi - P_Y f_i, and S_X, P_X f_i are orthogonal to P_Y f_i; factor 9 correct.
- **E projections.py:through_cell:265** (624). valid: Exchange of i and j maps the nine sums over a common cell into each other with the permutation of the code; rows remain only for types with a symmetry.
- **E projections.py:through_cell:267** (1,088). valid: Two counts of (i,j,z): 9 or 10 times the pair side equals 10 times the edge side with the multiplicities k-1, k or 10-k and the term j=i removed. My two direct counts agree (336 cases) and both sides are found separately in the rows, also for a z with a single back neighbour.
- **G projections.py:edge_energies:274** (1,242). valid: Average of the Gram matrix of f_j and P_j f_i for an edge.
- **G projections.py:grouped:177** (88). valid: Average of the Gram matrix of f_i, S_B, S_C, P_B f_i, P_C f_i and the sums of f_j over the partners grouped by adjacency, common neighbours and degrees; different groups lie in one context and are orthogonal. All columns matched with my own list.
- **I projections.py:edge_energies:275** (1,242). valid: Average of 10|f_i - P_j f_i|^2.
- **I projections.py:pair_block:112** (576). valid: Average of 10(1-9p_i-p_j) for two events of a context without a common neighbour; the direct proof in the report (Cauchy-Schwarz for E g_i, E=F-3/2-(3/2)|psi><psi|) is complete, so fact 3 is not even needed.
- **G twice_split:arrow:29** (68). valid: Average of the Gram matrix of nine vectors of the root and the sums of f_j over a partition of the partners (A: min(2,common) twice and degrees of j; B, C: adjacency and common neighbours). My own vector lists reproduce leading part and all columns, also for d=(k,k) where one variable serves both contexts.

### angles: 25 lines, 22,763 rows

- **E coupled.py:apply:115** (88). valid: t_i times (10 - t_i) and t_i times (10 - m) as sums over the other events of A (factor 9) and over the non-neighbours in B (factor 10); i=j and the edges are split off correctly.
- **E coupled.py:apply:117** (4). valid: Q, D, C are the traces sum tr P_XP_Y, sum tr(P_XP_Y)^2 - Q/2 + 3/8 and sum tr P_XP_YP_XP_Z; I compared the three variables with traces of 30x30 matrices, i=j enters through q^2 and qq'.
- **E coupled.py:apply:133** (24). valid: |P_C P_B g_i|^2 expanded in the basis C is the sum of |<g_j|P_B|g_i>|^2 over non-neighbours j in C; the class is read in the reversed order as it must be.
- **E coupled.py:apply:135** (20). valid: The same identity for the reversed class (d > d'), 20 rows.
- **G coupled.py:apply:57** (24). valid: Average of x x^T for x=(1,t,q,q'); the copy of the diagonal term is taken before the off-diagonal terms are added.
- **G coupled.py:apply:108** (4,000). valid: Average of the real Gram matrix of sqrt(t_i t_j), <g_j|P_B|g_i>, <g_j|P_C|g_i>; a column is omitted only if the type has no common neighbour there and then it is zero. Tested for every type that can occur, including self-dual ones.
- **G coupled.py:apply:143** (24). valid: Average of the real Gram matrix of (1-P_A)u and (1-P_A)v; off-diagonal -U because u and v are orthogonal.
- **G coupled.py:apply:145** (24). valid: The block is 200 times the average of <x_a|2.1(1-J)+3J-F|x_b> for x=(g,u,v), which I evaluated directly as an operator. Positive because F<41/20 on the complement of psi (incidence, section 5, re-derived).
- **I coupled.py:apply:65** (72). valid: Averages of qq', q(1-q-q'), q'(1-q-q'), with 1-q-q'=|g-u-v|^2.
- **I coupled.py:apply:96** (12,864). valid: Averages of (c-t_i)(c'-t_j), (c-t_i)t_j, (c'-t_j)t_i on a non-adjacent pair type, with the caps of facts section 6; all types that can occur compared.
- **I coupled.py:apply:110** (288). valid: Average of t_i t_j for a type without common neighbours.
- **I coupled.py:apply:112** (3,163). valid: 1-4|<g_j|P|g_i>|^2 >= 0 because g_i and g_j are orthogonal and 2P-1 is unitary; needs only non-adjacency.
- **I coupled.py:apply:114** (1,591). valid: The same for the second context; it is left out only for self-dual types where it repeats line 112.
- **I coupled.py:Q:159** (1). valid: Exactly Q <= 81/4 for the sum over ordered pairs of different contexts; row equals 81 minus 4 times my trace. The bound is proved in incidence section 5, checked step by step.
- **E pencil.py:apply:102** (2). valid: C = 60 sum_d E_d|z|^2 and X5 = 30 sum_d E_d Re<z|w>; the factor for d=(k,k) is halved correctly. Compared with traces.
- **G pencil.py:apply:90** (24). valid: Average of (a - b t) times the real Gram matrix of u, v, g-u-v, z, w, sqrt(10t) psi; computed directly from vectors.
- **G pencil.py:apply:91** (24). valid: The same Gram matrix with the weight t.
- **G pencil.py:apply:94** (44). valid: b times the averaged Gram matrix of z, t z, sqrt(10t)(psi - sum of f_y over N_C) plus t(a-bt)|z|^2 on the middle place; z is orthogonal to N_C. The mass of the correct (reversed) class is used.
- **I fastcancel.py:apply:55** (28). valid: 90 times the average of 9|P_T(f_i +- f_j)|^2 - 2(Z-Y) over ordered pairs i != j; own double loop agrees for a<b and a=b in both signs. The inequality needs only p_i+p_j>=1/9 and 0<=P_T<=1; determinant identity checked exactly for complex numbers, a direct search for a violation ends at 0.
- **E adjacent_mass.py:apply:38** (2). valid: Squares and mixed products of neighbour sums, expanded over ordered pairs with n common neighbours; i=j gives |N| t^2. Own count over the graph agrees with both sides.
- **G adjacent_mass.py:apply:61** (24). valid: Average of x x^T for x=(1,t,m,m',q,q'); the names of the four mixed entries mq, m'q, mq', m'q' are right.
- **I adjacent_mass.py:apply:62** (72). valid: Averages of mq-t, m'q'-t, (1-q-q')(10-m-m')-t, three Cauchy-Schwarz inequalities.
- **I adjacent_mass.py:apply:72** (44). valid: Average of (10k-9m)(9m-10(k-1)); both factors are nonnegative by p<=1/9 and row sum 1.
- **I adjacent_mass.py:apply:76** (264). valid: Averages of q, q', 1-q-q' times 10k-9m and 9m-10(k-1).
- **I adjacent_mass.py:apply:78** (48). valid: Averages of (10h-9m)(10l-9m') and (9m-10(h-1))(10l-9m').

### energies: 21 lines, 15,723 rows

- **G d19.py:apply:52** (636). valid: Average of the real Gram matrix of the two complex numbers G_ji and sqrt(t_i t_j).
- **G d19.py:apply:71** (24). valid: Average of the Gram matrix of g-u-v and -sqrt(10t)(psi-s-s'); for d=(k,k) twice the first sum is right.
- **I d19.py:apply:43** (2,484). valid: Averages of (a-bt_i)|G_ij|^2 and (a-bt_i)t_j; the edge energy uses the first root as weight.
- **I d19.py:apply:48** (138). valid: Tangent plane of the concave bound 1/(1/x+1/y+1/z) at (2/9,y0) with x <= p_j+1/9. Values, slopes 7/48, 27/169, 11/75, 20/169 and the sign of the y-derivative recomputed with fractions; j must be one of the two neighbours in the context with two, which is what the code takes.
- **I d19.py:apply:51** (636). valid: Average of (a-bt_i)(c-ft_j) on an edge type.
- **I d19.py:apply:63** (44). valid: 100 E_d[delta_i sum of delta_j over the non-neighbours in Y], since the ten delta_j sum to 1.
- **I d19.py:apply:70** (24). valid: Average of (a-bt)(1-q-q').
- **I d19.py:apply:73** (1). valid: 10(2-e) with e the sum of delta_i delta_j over all edges; e<=2 because three events, one per context, span at most two edges. My direct sum over the edges gives the row.
- **G variance19.py:apply:49** (68). valid: For each sector 9 times [(L-m) Gram + square of (0,m,t,1) + t(mq-t) on the first place]; compared entry by entry for all three sectors, third sector with K=11-k-l.
- **G variance19.py:apply:57** (24). valid: Average of the Gram matrix of t g, u, v, g-u-v.
- **I variance19.py:apply:32** (24). valid: Average of t(a-bt).
- **I variance19.py:apply:48** (68). valid: 9 E_d[(a-bt)(Lq-t)] with Lq>=mq>=t.
- **E curvature.py:apply:69** (1). valid: Sum of Re tr P_XP_YP_XH = Q+16 X5-54 minus the diagonal part; Q, X5 compared with matrix traces and the row vanishes.
- **G curvature.py:apply:47** (2,038). valid: Average of the Gram matrix of sqrt(10t_i) S g_j and sqrt(10t_j) S g_i; the off-diagonal entry is the full S^2 element computed with S as operator.
- **G curvature.py:apply:62** (2,038). valid: Ten times the averaged real Gram matrix of sqrt(t_it_j), <g_j|P_Y|g_i>, <g_j|P_Z|g_i>, <g_j|S^2|g_i>; columns without common neighbour vanish. Every type that can occur compared.
- **I curvature.py:apply:46** (2,038). valid: 100(delta_i delta_j - |<S g_j|S g_i>|^2), Cauchy-Schwarz with |S g_i|^2=1-9p_i.
- **I curvature.py:apply:49** (4,076). valid: 16-90(p_i+p_j)+540 Re<P_Yf_i|P_Zf_j> > 0: the sum of squares of the report is an identity (200 exact random points), its constant is 15.98949<16; the audit has a different proof of the same constant.
- **I curvature.py:apply:71** (1). valid: Equals 10[tr F H^2 - sum_X tr(P_XH)^2] = 10 sum_X |(1-P_X)HP_X|^2; evaluated directly with 30x30 matrices.
- **G pair_charge.py:add:18** (636). valid: Same Gram matrix as curvature:47 for an edge, with the coefficients (1,-9,-4,-4,4); tested for all edge types incl. d=h.
- **G pair_charge.py:grouped:50** (88). valid: 100 E_d of the sum over j in N of delta_j <x|1-J|y> - Re conj<Sg_j|x><Sg_j|y> for x,y in g-u-v,u,v and N = neighbours or non-neighbours; computed with S=2F-3-3J as operator. Positive as Sg_j is orthogonal to psi and |Sg_j|^2=delta_j.
- **I pair_charge.py:profile:26** (636). valid: 100(delta_i delta_j - |<g_j|S^2|g_i>|^2) on an edge type.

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

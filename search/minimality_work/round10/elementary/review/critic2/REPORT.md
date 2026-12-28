# Second reading of four reports: types, incidence, words, paths

Subject: types/REPORT.md (13 code lines), incidence/REPORT.md (15 code lines and the two spectral facts), words/REPORT.md (18), paths/body.md (23), together 69 code lines.
Task: refute them.

## 1. Result

**No line is refuted.** For each of the 69 lines I read the code, derived the row by hand from the definitions in evalmodel.py, and compared it with the statement in the report. The statements describe the
rows that the code appends, including the factors (9 and 10 for the partners, 10 - d for non-neighbours, 1/m and the common denominator), the exchanged contexts and the pooled classes. Each of the 48 lines with inequalities
or Gram blocks was also compared with a witness of my own (section 4), and each of the 21 equation lines was evaluated. The two spectral bounds, the list of pair types and the facts that the four reports take over are proved
with the hypotheses that are needed (section 5). There is no disagreement with the audit of the other author in a statement, a constant or a hypothesis (section 6). What I found are three defects of the text (section 7);
none of them touches a row.

Notation: E_i = (1/60) sum over the six orders (A,B,C) and the ten i in A; T = 10 p; s = sqrt(p); delta = 1 - 9p; z_ij = |<g_i|g_j>|^2; N_B, N_C = neighbours of i; u = Bg_i, v = Cg_i, z = CBg_i, w = BCg_i, U = (1-A)u, V = (1-A)v;
F = A + B + C, S = 2F - 3 - 3 Psi, Psi = |psi><psi|, so S psi = 0 and |S g_i|^2 = delta_i; W_0..W_8 = f_i, n, m, Bf_i, Cf_i, Cn, Bm, CBf_i, BCf_i with n, m the sums of the f_y over N_B, N_C.

## 2. Coverage

A script compared used_lines.json with parts.txt: the 140 used code lines are divided among the parts without gap or overlap (angles 25, base 25, paths 23, energies 21, words 18, incidence 15, types 13), and each of the 69 lines
treated here is stated in its report.

## 3. Line by line

All lines: valid. The reason names the witness or the point I doubted first.

### types
| line | reason |
|---|---|
| E elem.py counts:99 | Edges between A and B counted from both sides; the term j = i is the first entry of the class; 9/540 = 10/600 = 1/60. |
| E elem.py counts:100 | Edges between B and C counted from both sides; the table for C is the table for B of the reversed class. |
| I elem.py build:93 | 10 E_i(1 - 9p_i - p(far events of A)) >= 0. "Far" = no common neighbour in either context, in the code and in the fact. The direct proof in the report is complete. |
| I elem.py counts:102, counts:103 | At most one event per context has a single neighbour (delta >= 16/25, the ten delta sum to 1). In 102 the root has no entry 1, so it is not counted. |
| I elem.py problem:110 | Row = (number of events with a single neighbour) - 1. |
| I elem.py profile:75 | A nested pair of neighbourhoods excludes the paths of one order, so p_i + p_j < 8/45 = 16/90. |
| I elem.py profile:81 | Different common neighbours have different nonempty sets of neighbours in a set of u events (no twins), so at least "need" of them have at most two; for these delta >= 1/15 (exact, attained by the cap of (2,4)), for u = 1 delta >= 16/25. |
| I elem.py profile:84 | Tangents of the concave function phi at 1/9 and 4/45, exact. |
| I elem.py profile:87 | Every ratio in the 8,625 rows equals the exact maximum over the rectangle, or 2/5 for the classes (1,2) to (1,8). |
| I marginals.py capacity:82 | Triples (i,z,j) with D(z) <= beta < cap(i,j); sums of 1, 10 - 9T_i, 10 - 9T_z, T_i(1 - z_iz). D(z) <= cap(i,j) holds for every triple, so the difference of the two tables is a sum over triples. |
| G marginals.py capacity:83 | The same triples, Gram matrix of f_z and P_z f_i. |
| E fan.py apply:127 | Four double counts, seven rows per class. In the first family the missing term j = i vanishes; in the second one it is the term with the constant d_B(i). |

### words
| line | reason |
|---|---|
| E edge_commutator.py build:83 | <g_j|g_i> = 0 outside N_B, so the sum over the neighbours is the full sum over B. |
| E edge_commutator.py build:84 | ABACB and ABCBC are both of the cyclic form xyxyz; the sum over the six orders is the same. |
| E edge_commutator.py build:139 | Reversal of a non-adjacent pair maps (e0,...,e4) to (e0, e1, e2, e0-e4, e0-e3), conjugated; the row for a = 1 is empty. |
| G edge_commutator.py build:68 | Gram matrix over adjacent pairs of (<g_j|g_i>, s_i s_j, <g_j|U>, <g_j|V>, <g_j|z>). For d = h the variables are merged by V <-> -z; tested separately. |
| G edge_commutator.py build:107 | Gram matrix of (1 - projection onto N_B and N_C) applied to g, s psi, U, V, z, w. |
| G edge_commutator.py build:120 | Gram matrix over the non-neighbours of (w, s psi, U, V, z); the first two rows are full sums over B minus the neighbours. |
| G edge_commutator.py build:134 | Gram matrix of (1 - B) applied to g, v, U, V, z. |
| E rootwords.py build:195 | Cyclic invariance of the trace, real part, and the sum over all orders. |
| E rootwords.py link:224, link:225 | <Au|z> = [bacb], <Au|w> = [babc]. |
| E rootwords.py link:238 | Neighbours plus non-neighbours give the full projection B between U, V, z. |
| E rootwords.py root:169 | <g|S^2 AB g>: the term j = i is delta_i q_B, the other partners give k. |
| E rootwords.py root:176 | <g|S^2 A S^2 g>: the term j = i is delta_i^2, 100 - 180T + 81T^2. |
| G rootwords.py matrix:136 | Six blocks per class. F <= 41/20 is used only in the one with 410, -200, +19, which is 200(41/20 - F) on the complement of psi and 0 on psi. Three blocks use X S^2 X <= X - Psi (trace 1, psi in the kernel), one uses the trace d_B + d_C of (2F-3)^2 on the span of N_B and N_C. |
| G rootwords.py pairs:219 | Partners j of the same context; <g_j|x g_i> for x = B, C, CB, BC and the numbers 10 s_i s_j per group. The term j = i is q_B^2, q_C^2, q_B q_C, and 0 for CB, BC. |
| I rootwords.py root:163 | h q_B - |Su|^2 - 9p_i >= 9(q_B p(N_B) - p_i) >= 0. |
| I rootwords.py root:164 | The same for w, which lies in the span of the 10 - h non-neighbours. |
| I rootwords.py root:167 | 10(q_B sum of delta over N_B - |Su|^2) >= 0, a sum of squares over the pairs of neighbours (Lagrange). |

### incidence
| line | reason |
|---|---|
| E incidence.py apply:55 | Sum over N_B of <f_y|CB f_i> = <Cn|CB f_i>. |
| I incidence.py apply:58 | |<g_y|S^2|g_i>|^2 <= delta_y delta_i for non-neighbours; the coefficients (4,-9,-4,-4,4) follow from the nine products in F^2. |
| G incidence.py apply:64 | Gram matrix over non-neighbours of (w, r, U, V+z, k r); it is 54 with two rows added. |
| G incidence.py apply:72 | 5 Gram(X, 3 s Z) + 5 diag(0, delta |Z|^2), X = (1-A)(n +- m), Z = U +- V. |
| G incidence.py apply:79 | 100 Gram((1-A)(n+m), f_i - p_i psi, S f_i). |
| E incidence_projection.py apply:48 | Edge reversal with the exchange of A and B, respectively A and C. |
| E incidence_projection.py apply:49 | Four double counts; the term j = i of the fourth is h_0(p_i - 9p_i^2). |
| G incidence_projection.py apply:54 | 800 times the Gram matrix over non-neighbours of (w, r, U, V, z, k r). |
| G incidence_projection.py build_degree:102 | Gram matrix of the A W_a and the group sums of the partners in A. |
| G incidence_projection.py build_degree:103, build_degree:104 | A - Psi and 1 - A are projections. |
| G incidence_projection.py build_degree:124 | X - Psi - X S^2 X >= 0; in the formula for R the terms <AW|AW'> cancel and the state term is -9. |
| G incidence_projection.py build_degree:130 | Lagrange identity for S on the span of N_B plus 10(aa - bb T_i) q_B sum of delta, which is >= 0 by the cap. |
| I incidence_projection.py build_degree:131 | The trace bound for psi - n on the non-neighbours in B. |
| G incidence_projection.py build_degree:145 | Weight aa - bb T_i >= 0 times Gram matrices of A - Psi and of 1 - A. |

### paths
| line | reason |
|---|---|
| E swapped.py apply:83 | All neighbours of j are common, so <g_j|S_X(i)> = <g_j|psi>. |
| E swapped.py apply:89 | Three double counts; the constants 1, 1, 0 are the terms j = i. |
| G swapped.py apply:77 | Gram matrix of f_j, P_j S_B(i), P_j S_C(i); a row without common neighbours is zero and left out. |
| I swapped.py apply:90 | Variance over the m common neighbours; multiplicity d_A(y) - 1 or d_A(y). |
| I swapped.py apply:91 | Variance over the k - m other neighbours of j; multiplicity 10 - d_A(y); adjacent pairs (m = 0) are included. |
| E swapped_twice.py apply:43 | |P_C S_B(i)|^2 counted in two ways. |
| G swapped_twice.py apply:42 | Components of S_B(i), P_B f_i and psi along the non-neighbours in C; the class of i is reversed in the table that is used. |
| G pathcov.py apply:30 | Gram matrix of 1 and 10<f_i|f_j>. |
| I pathcov.py apply:28 | T_j z_ij(a - bT_i) >= 0 by the cap of i. |
| I pathcov.py apply:35 | D_i = d_B sum |x_j|^2 - |sum x_j|^2 >= 0 with sum x_j = T_i; second row with the weight (a - bT_i)/T_i. |
| G pathcov.py apply:63 | Vectors 1, (Re x + Re y, Im x, Im y), T_y: for complex vectors the imaginary parts only enlarge one diagonal entry, and the variable is defined with them. Pooled classes only add Gram matrices. |
| G pathcov.py apply:71 | Every path belongs to exactly one class, so the block is the zero matrix. |
| E wedges.py apply:70, apply:82 | Sums over all neighbours, respectively over all classes of neighbours. |
| E wedges.py apply:130 | Bucket a = b = 0 of pairs in one context: two events with at most two neighbours in the context of the centre share at most one of them (no twins), so m = 1 and equality holds. |
| G wedges.py apply:57, apply:101 | Gram matrices of the numbers (1, T_i, T_j, z_ij) and (1, T_i, class sums). |
| I wedges.py apply:60, :63, :80, :85, :90 | T(10 - 9T); z(1 - z); products of nonnegative sums; z(1 - q_B - q_C) with q_B + q_C <= 1; (sum z)^2 - sum z^2. |
| I wedges.py apply:132 | Variance over the m common neighbours. For a = b both sides count ordered pairs; i = j is removed by the sum of z^2 for pairs in one context. |

## 4. Own tests

All scripts are in this directory. They use bench.py for the rows and values; the formulas are written from the statements, not taken from the scripts of the referees.

* **own.py** (15 lines I trusted least, and wedges 130): marginals 82, 83 (both kinds), swapped 90, 91, swapped_twice 42, pathcov 63, 71, wedges 130, 132, edge_commutator 68 (d = h separately), rootwords 167, 219,
  incidence_projection 54, 130, 131, 145. **own2.py**: the other 33 lines with inequalities or Gram blocks. Each row is compared with an explicit sum of squares or an explicit Gram matrix computed from the overlaps
  <g_i|g_j> and <g_i|psi>, so the test checks the reason for nonnegativity and not only the value.
  141 configurations: 41 graphs of incidence/graphs_walk_1 to 4, 12 stored graphs, 4 random graphs with a leaf, and 84 graphs which choose.py selected from the 1,885 graphs of the part types because they contain pair types that
  were still missing; 42 of the 44 ordered degree classes occur. No deviation: largest relative difference 4e-12 in swapped 91 (values up to 2e3), otherwise below 3e-13.
  9,624 of the 11,487 rows were met with a nonzero value (unmet.log); section 8 says what the others are.
  The rows of elem.py 75, 81, 84, 87 belong to single types; there all 9,753 rows were compared exactly with the coefficients of the statement, and the hypothesis was checked for the type.
* The classes (1,2), (2,1) occur in no graph and in no realization: if x has the single neighbour y in B and two neighbours in C, then d_C(y) = 10 - 2 = 8, hence d_A(y) = 1 because d_A(y) + d_C(y) <= 9, and x, y would be the
  single neighbours of each other, which p_x < p_y and p_y < p_x exclude. The rows of these classes hold with all terms zero.
* **equations.py**: all equations of the four parts on 111 configurations. Every row vanishes to 6e-13 of the size of its terms; 1,323 of the 1,431 rows have nonzero terms, for example 126 of the 132 rows of build:83, 252 of 264 of
  link:238, 294 of 308 of fan and 147 of 185 of swapped 83.
* **mytypes.py**: own enumeration of the names of pairs from Theorem 2 of the report types: 4,897 + 2,896 + 864 = 8,657 names, 3,234 types, 1,646 without a leaf, exactly the two lists of the certificates. Without strict
  expansion: 13,406 names and 4,924 types, exactly the names of the stored model. The report paths works with this larger list, which is harmless.
* **graphtypes.py**: 1,398 graphs (stored, walk, random). For 773 of them all properties were verified directly (maximal triangle-free, expansion for all 1,023 sets in all six directions, at most one leaf per context, no two events that
  are the single neighbours of each other); all their pair types are in the list, 4,456 of the 8,657 names occur. **mutual.py**: the stored graph 155 of graphs2.txt has all these properties except the last one, and one type outside the
  list. So the last property (Lemma 1(f) of the report types), which is a fact about probabilities and not about graphs, is needed; the report names and proves it.
* **exact.py** (fractions): two events: the 9 x 9 matrix has positive leading minors, identity 31(135 - 120d - 8u + 32c); three events: coefficients -9/961, 67/3255, -65/2604, and the coefficient of t_r is negative for K = 1, 2, 3; four and
  five events: -5/24 and 1/15; all caps by an own maximization with a supporting plane; the constants 1/15 and 16/25 of line 81; the tangents of line 84.

## 5. What the reports take over, and where it is proved

| taken over | used in | proved in | checked by me |
|---|---|---|---|
| p <= 1/9 | types 81, 82, wedges 60, incidence (delta >= 0) | facts 1 | by hand |
| paths, no twins | types: list, 75, 81; wedges 130 | facts 5 | by hand |
| caps | types 87, pathcov 28 and 35, incidence_projection 130 and 145 | facts 6, types 3.10 | exact.py, own2.py |
| expansion of 1 to 9 events | list of types | facts 7 and 10 | by hand and exact.py, all cases; it needs exactly ten events in the two contexts, which holds here |
| single neighbour | types: list, 81, 84, 102, 103 | facts 8 | by hand, exact.py |
| pairs without a path, far pairs | types 75, 93 | facts 9, types 3.3 | by hand (the two squares and Cauchy-Schwarz) |
| maximality | list of types | facts 11 | by hand |
| from the support graph to the completed graph | all | facts 4, types Lemma 1 | by hand: neighbourhoods only grow; "no path" and "no edge" pass to the support; a single neighbour in the completed graph is the single one in the support |
| completeness of the list of types | all sums over partners in words, incidence, paths | types, Theorem 2 | mytypes.py, graphtypes.py |
| F <= 41/20 on the complement of psi | rootwords 136, one of six blocks | incidence 5 | all steps recomputed by hand: traces, dimension >= 18, comparison lemma, the four estimates, 6776/1125 > 6 |
| Q <= 81/4 | coupled.py:Q:159 (part angles) | incidence 5 | the same; the row is 81 - 4Q |
| table of second projections and group sums | incidence_projection 102 to 145 | base 4 | statement compared; own.py and own2.py compute the rows without this table |
| one variable for all names of a type | all | base (identify:104), types after Theorem 2 | rows with exchanged contexts tested |

The spectral theorem needs three projections of rank ten with a common fixed vector and tr(ABC) = 1, which follows from the absence of triangles. No bound on the dimension, no degree and no maximality is used. The hypotheses of all facts agree with the setting of
the four reports: exactly ten events per context, all probabilities positive, completed graph.

## 6. Comparison with the independent audit

Compared: MIDDLE.md (elem, swapped, swapped_twice, pathcov, wedges), high/proof.md (edge_commutator, rootwords, incidence, incidence_projection), SPECTRUM.md, and base/README.md for marginals and fan.
**No line with a different statement, constant or hypothesis.** Differences of form:

* SPECTRUM.md pads the space to dimension 19 + q; the report incidence proves dim W >= 18 instead. Same trace identities, same constants 81/4 and 41/20.
* Fact 8 is written in the audit with ordered pairs of events of different contexts, in the report with all ordered pairs of different events. Pairs of one context contribute 0, so the number is the same.
* The audit writes the rows of capacity with q <= k < b, the report types with D(z) <= beta < cap(i,j): the same triples.
* The audit mentions that wedges 130 is also reached by an empty bucket. In the stored model there are 30 buckets, 29 rows of 132 and one of 130, none empty; the row would be right anyway, since every term of the left side belongs to a pair with a common neighbour.
* The report paths uses 13,406 names, the report types and the audit's filtered count 8,657 (3,234 types). Superset, see section 4.

## 7. Defects of the text

1. incidence/REPORT.md, section 6 contains the unfilled placeholders "@TOTAL@" (line 312) and "@TABLE@" (line 323). The result exists in incidence/table.log: 81 configurations, 50 with a leaf, no failure, 351 rows, largest deviation 1e-11 at values up to
   1.3e3. To be filled in before the text is used.
2. paths/body.md and paths/REPORT.md, section 2: "By facts 4 and 6 there is at most one event per context with a single neighbour". Fact 4 and the sum 1 of delta over a context are enough; expansion is not needed.
3. types/REPORT.md, section 0: the sentence on the weights ("is 1/60 times the number... i.e. 9 (weight 1/540) = 10 (weight 1/600) = 1/60") is garbled. Meant is 9/540 = 10/600 = 1/60, which is used correctly afterwards.

None of them affects a row or the theorem.

## 8. Limits of this reading

* Not redone: the other parts (base, energies, angles, checker) and the numerical runs of the referees.
* Formal configurations have the right zeros, row sums and probabilities but no positive Gram matrix. So the tests confirm identities and witnesses; the step from the witness to the inequality rests on the hand derivations and on the facts
  of section 5.
* 1,863 rows with inequalities or Gram blocks were never met with a nonzero value: 1,133 contain only pair types outside the list of Theorem 2 and are zero in every realization; 483 contain only types that occur in none of the 1,885
  graphs; 114 are zero in every graph that contains their types (variance of a single number, exactly one single neighbour in a context, no triple); 133 are products of class sums whose combination of classes did not occur. The code treats
  them by the same formulas as the tested rows; for them only the derivation by hand counts.

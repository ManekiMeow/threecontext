# Area "rest": squares rows (R1), presence and conditional rows (R2), coverage of the row comparisons (R3)

The checked programs are in `search/unequal`. Own programs: `../programs/rest` (`r1_own.py`, `r1_test.py`, ..., named at each item)
and `../programs/rows` (called `rows/` below).

## R1. joint_squares.py:22, the two rows 3*two - three >= 0 and two + light - 3*incl >= 0

**Verdict: ok.** Used in X, Y, XY only (`joint_five.py:98`), where no event has five neighbours between the tens.

*Statement.* Two tens A, B of a positive (10,10,c) realization, any triangle-free extension, all degrees between A and B at most four
(both directions). N_j = number of unordered pairs inside a ten with exactly j common neighbours in the other ten (both tens together),
L_j = those with an endpoint of degree three towards the other ten. Then 3 N_2 >= N_3 and N_2 + L_2 >= 3 L_3. Nothing is assumed about
the third context, maximality or the field; overlaps on edges may vanish.

*Facts used, with own proofs.*
 1. *No two rows of a ten have the same list in the other ten* (hence no pair has four common neighbours). Equal lists allow the merger
    f_i+f_j (a triangle at the merged event would be a triangle at i or at j), giving contexts of 9, 10, c positive events. With nine
    events all p_i = 1/9, D g_i = 0, <g_i,Qg_j> = delta_ij/4 + 1/12, so every pair of the nine has a common neighbour in B, every b has exactly
    three neighbours (g_b* sum g_i = 3 sqrt p_b and every edge has overlap sqrt p_b), 36 pairs / 3 = 12 > 10 events. Checked line by line.
 2. *No complete 3x3 block.* A fourth common column would give equal lists, so with degrees <= 4 only two column patterns exist (own
    enumeration): (4,1,1,0,1,0,0,3) and (5,1,1,0,0,0,0,3) in mask order. Take the three rows on the side whose three events have the larger
    mass (allowed, because the degree cap holds in both directions). `r1_own.py` gives an own integer certificate for each pattern: an integer
    combination of my own relations is positive definite (exact elimination). The first pattern needs the mass order, the second does not.
 3. *Five rows of a ten are not confined to five columns of the other ten.* Case m = v = 5 of strict expansion. Own derivation: with
    d = |sum_S f|^2, u = |sum_U f|^2 (scale 9p) and Z_j = V_j - (X+psi)/5 one gets d/15 <= 9 - (d+u)^2/9, so d+u < 9; the same for the
    complementary five and five gives 18-d-u < 9. Contradiction. Purely analytic, no certificate, any third size.
 4. *At most one inclusion between the lists of a ten towards the other ten.* Lists have sizes 3 and 4 and are distinct, so an inclusion adds one
    element. After replacing every C-list by the union of the C-lists of the rows with a containing B-list (no triangle arises) the B-inclusions
    are reversed in C. Own certificates (`r1_own.py`): the pair has mass < 4/25; two inclusions with a common smaller row, and with a common
    larger row, are impossible. Two disjoint inclusions cost 2(2-9*4/25) = 28/25 > 1 of the deficit sum(1-9p) = 1. Chains need three sizes.
    The constants 109/711 and the K(2,5) result of PAIR_FIVE.md are not used; only its type of relations. My relations are a coarser system
    (full projections instead of projections onto cells, no "matrix form of the group bound") and suffice.

*Counting.* Join a pair {i,i'} of one ten to a pair {b,b'} of the other if they form a four-cycle. A pair with 2 (3) common neighbours has 1 (3)
neighbours, all others none (4 is impossible by fact 1). If {i,j} has common list U, |U| = 3, a neighbour {u,u'} of it with three common neighbours is {i,j,k}
with k meeting U exactly in {u,u'} (fact 2), so different neighbours give different k. If that neighbour has only neighbours of degree 3, then
|N(i)&N(k)| = |N(j)&N(k)| = 3 forces the fourth elements of N(i), N(j) into N(k), so N(k) lies in U + these two. Three such neighbours would confine
i,j,k1,k2,k3 to five columns (fact 3). Hence 3f <= 2N_3 for the number f of "full" vertices and N_2 >= N_3 - f >= N_3/3. For the second row,
{i,j} counted in L_3 with |N(i)| = 3 has N(i) = U in N(j); fact 4: at most one such pair in each ten. Each of its three neighbours is either in N_2
(charged once, it has one neighbour) or gives the pair {i,k} with exactly two common neighbours and |N(i)| = 3, i.e. a member of L_2; these are distinct. So
3L_3 <= N_2 + L_2.

*Program.* `count` = 90 * average frequency of ordered pairs (two physical orders, 10*9 ordered pairs), i.e. unordered pairs of both tens together;
`p.counts[1][2]` is the number of common neighbours in the other ten, `p.degree()[0]`, `p.degree(1)[0]` the degrees towards it. Line 11 tests the cap
for all profiles; the catalogue is symmetric, so both endpoints and both directions are covered.

*Tests* (`r1_test.py`). (a) my relations on formal data: 14268 equations vanish, 1165 inequalities equal the direct expressions, 8e-15.
(b) annealing over 10+10 bipartite graphs with exactly the four facts as constraints: 17749 admissible graphs, minimum of both expressions 0
(attained, N_3 up to 7, L_3 up to 2): no counterexample, and the two rows are sharp consequences of the four facts.
(c) the real `joint_squares.apply` on the real catalogues X, Y, XY, evaluated in exact fractions on 37 + 67 + 35 maximal triangle-free graphs of
these cases: equal to direct counts, all positive.
The predecessor's `rows/types/test_squares_inputs.py` checks the author's own certificates for the same five tests in exact arithmetic.

## R2. Presence rows, conditional rows, the eight domains, flags

### R2a. The eight domains (joint_five.py:40-57)

**Verdict: ok.** Setting after strict expansion: every directed degree of the maximal triangle-free extension is 3, 4 or 5.
X = events of the eleven with a five towards at least one ten, Y = events of a ten with a five towards the eleven, Z = events of a ten with a five
towards the other ten. A graph has a unique set F of non-empty families, F one of the eight subsets of {X,Y,Z}; "34" is the empty set.
 * `families` returns exactly this: for the eleven "X" if 5 occurs, for a ten "Y" from the degree towards the eleven and "Z" from the degree towards the
   ten, "YZ" for the label (5,5). `allowed(case,o,d)`: all families of the label lie in the case. `records(case)`: both ends of the pair allowed.
 * Own check (`r2_domains.py`, own reading of the labels): `records(case)` equals {pair type in the full list of 2420 : families of both ends in case},
   for all eight cases: 611, 979, 1073, 1034, 1511, 1486, 1856, 2420 types. `prune` removes nothing in any of them (own second implementation of
   prune agrees); for "34" the list made with upper degree 4 equals the restriction of the list with upper degree 5. No type has an event of the eleven with
   fives in both directions. (Pruning would be harmless anyway: a real event has a partner in its own context and a neighbour and a non-neighbour in each other one.)
 * 478 labelled maximal graphs (41, 40, 49, 43, 53, 40, 72, 140 graphs with exact family set 34, X, Y, Z, XY, XZ, YZ, XYZ; 117 of them have an event with
   fives in both directions): all pair types lie in the domain of the exact set, and in the domain of another case exactly if that case contains the set.
 * The model of a case adds N_g >= 1 for g in the case. So a graph with exact set F satisfies the hypotheses of the model F, and the eight
   certificates cover all graphs. The labels with suffix 55 are not needed for this cover.

### R2b. Presence rows (joint_five.py:103-149)

**Verdict: ok.** For the class counts n_i, t_i (number and 10 times the mass of the events with label i in one labelled graph) `joint_population` holds the averages
over the two physical orders of the products n_i n_j, n_i t_j, t_i t_j. The products are taken in one graph before averaging. With N_g = sum of n_i over the labels whose
families contain g, the rows are averages of
 (131) N_g - 1; (134) (N_g-1) n_i, (N_g-1) t_i, (N_g-1)(10 n_i - 9 t_i); (138) (N_g-j)(N_g-j-1), j = 1..10 for X, 1..19 for Y, Z; (140) (N_g-1)(N_h-1).
All factors are nonnegative (p <= 1/9 gives 10 n_i >= 9 t_i; consecutive integers for 138), in each order, and N_g is the same in both orders since exchanging the tens
permutes the labels inside a family. A label (5,5) of a ten is contained in the group of Y and in the group of Z, so such an event counts once in each; Y counts events of both
tens together (at most 20), X events of the eleven (at most 11), which gives the ranges of j. Nothing else is used.
*Comparison with own direct values* (rows/types/test_rows.py, definition of N_X, N_Y, N_Z written from the text, run here on the XYZ model): see R3; 40 graphs with
exact family set XYZ and 19 graphs with an event with fives in both directions; largest deviation 6.4e-14.

### R2c. Conditional rows (joint_five_marks.py)

**Verdict: ok** (constants 2431/9000, the caps `upper`, and 5max(1,l-1)-9t-3M belong to other areas; their use here is correct).
For a root i with marks m(i) in {1, t, t^2, M_B, M_C, z_B, z_C} the row source is the average over i of (N_g - 1) m(i) = ([i in g] - 1) m(i) + sum over all other events y of [y in g] m(i).
`_weights` starts with ([root in g] - 1) z and adds, for home 0, 1, 2, partners (a-1, b, c) times the pair average with [partner in g]; the partner's degree pair is brought
into the order (towards the first, second remaining context) used by `classify`. I checked the three homes separately. Projection marks are available for a partner only if the pair type
stores them; otherwise the whole mark is dropped (None), and `_positive` then merges the sector with the complement, which is a weaker statement.
`_positive` lists, all before the nonnegative factor N_g - 1 and hence before averaging: [[1,t],[t,t^2]]; P-Qt and t(P-Qt); in a ten 9000t-2431 and its product with P-Qt; 10k-9M, 9M-10max(0,k+9-n);
opposite a ten 5max(1,l-1)-9t-3M with l the number of missed events of the third context (a - of that list), the Gram of (P_S psi, P_S f) = [[M,t],[t,z]] and Cauchy 10 min(9,k) z >= 9t^2
(M <= 10 min(9,k)/9); the Gram of the remaining sectors with common last column. For hidden sectors with bounds k_1..k_r the last row uses sum z_j >= 0.9 t^2 sum 1/k_j: correct.
`contacts` (lines 158, 159) is used in XZ only.
*Comparison:* `triples/check_marks` rebuilds every row at each root from vectors and multiplies by N_g - 1 counted by definition (R3).

### R2d. Hypotheses behind the rows of the eight models, flag by flag

| flag / option | value in the eight models | what the rows need | status |
|---|---|---|---|
| `minimal` (joint_counts.py:68, 73, 129, 160) | True | two events of a context have different lists towards each other context; one-step pairs | holds at (10,10,11): equal lists towards one context allow the merger (a triangle at the merged event would lie at one of the two). Merging in the eleven gives (10,10,10), excluded by exclusions/14; merging in a ten gives nine events opposite a ten, impossible. Constants and uniqueness of one-step pairs: area expansion, E3 |
| `require_leaf`, `high` (joint_counts.py:164, 168) | False, None | - | no rows |
| maximality (joint_simplex_two.py:97-113, joint_triples_private.py, joint_corr_any.py, pair list) | used | a non-edge between contexts has a common neighbour in the third | holds: E is a maximal triangle-free extension, edges may have overlap 0 |
| `maximal` in joint_capacity.py:107 | True | two-element lists | no rows, all degrees >= 3 |
| `principal`, `low` in joint_limits.py | True, False | largest cos^2 between two tens <= 0.9997; constant 117 without assumption on degrees | constants in area spectral |
| `sign_gap` in joint_limits.py:30 | False | with True: defect >= 192; the row used is defect >= 0 | trivially valid |
| `"four"` in joint_tensor.py, `"full"` in joint_refine / population / covariance, `"joint"`, `"degree"`, `"deficit"` | - | select test vectors or stored moments only | no hypothesis |
| `mode="balance"` in joint_edge_totals.py | default | sum of degrees = number of edges, both sides | identity |
| `mixed_low_reverse` | called | degrees <= 2 | no row at degrees 3..5 |
| `selected`, `full` in joint_squares.py:27, 29 | False | - | no rows |
| joint_squares.py:22 | only if Z is not in the case | no five between the tens | condition `"Z" not in case` is exactly this; line 11 stops otherwise |
| `--cycles` (joint_triples_cycles.py) | see flags | for a four-cycle y,z in A; i,j in B the C-lists of {y,z} and {i,j} are disjoint, deficits >= 0 | only triangle-freeness |
| no double four, joint_range, joint_inventory, joint_correlation, joint_degree_lists, spectral_cap | not called | - | no rows in the eight models (joint_index.txt and the traced models agree) |
| joint_corr_any.py:91, `u` | min(e-2, 1 or 2) between tens | no complete 3x3 block at degrees <= 4, no complete 3x4 block at degrees <= 5 | see below |

*joint_corr_any.py:91.* I re-derived the note JOINT_CORR_ANY.md. With V = N_B(i) cap N_B(j), m = |V| >= 3, z_v = |V cap N_B(v)|: sum of k + l(d_C(u)+d_C(w)) - 4 m_C(u,w) over pairs of V is
k C(m,2) + sum_v (l(m-1)z_v - 2z_v(z_v-1)). Adding F_1(z) = z(z-1), F_2(z) = 4 (z >= 3) leaves for l=1, m=3: 2 at z=1; l=1, m>=4: at least m-z; l=2: at least 4 (z>0). At least L of the z_v are
positive by maximality and sum z_v <= mf, which gives `reward`. Charge: z_v <= min(h,d-1) by distinct lists, at most a-1-d_A(v) partners, sum <= h(e-1), each triple has at most u further
common neighbours; F_1 is convex on integers (differences 0,0,6,6,8,...), so the budget maximum is as coded. The factors C(a,2), C(b,2), ac and the order of the halving are right.
The value u = 1 at degrees <= 4 is fact 2 of R1. The value u = 2 at degrees <= 5 needs "no complete 3x4 block between two tens": own proof in `r2_block34.py`. The three rows have distinct lists with at most one further
column, so only the patterns (3,1,1,0,1,0,0,4) and (4,1,1,0,0,0,0,4) exist; for both an integer combination (scale 100) of the relations of `r1_own.py` is positive definite (exact elimination).
Any third size, real or complex. The case distinction of THREE_BY_FOUR.md (168 patterns, third size eleven) is not needed at degrees <= 5.

## R3. Coverage of the row sources of the certificates XYZ and YZ (second)

### R3a. Which sources are used

`build_model.py` rebuilds a final model with the author's builder and the flags of the certificate, records the source line of every row and asserts that the numbers of equations, inequalities
and Gram blocks agree with the lengths of the three lists in the certificate.
 * XYZ: 283 sources, 99883 rows, 78647 of them with a nonzero multiplier (from 261 sources). All 283 counts "used/rows" agree with the last column of joint_index.txt. The other 92 lines of that file are
   45 coordinate sources (V.*) and 47 sources without a row in XYZ.
 * second YZ certificate (joint_list_variance.py used, the two rows 117, 121 not present): 281 sources, 77684 rows, 60301 with a nonzero multiplier. All 281 occur in the XYZ list; only joint_screen.py:167 and joint_limits.py:57 are missing
   there. The YZ pair types (1856) are a subset of the XYZ pair types (2420), and the rows are built by the same functions. So one table serves both.
 * The 22 sources of XYZ without a nonzero multiplier are kept in the table, because the certificates use bounds of the variables that may come from any row.

### R3b. The comparisons

Method (that of the predecessors; their programs are in `rows/`, small repairs listed below): take a graph of the class (contexts 10, 10, 11, maximal, triangle-free, degrees 3..5) and a
random Hermitian Gram matrix that satisfies the linear state equations and the zeros of the graph ("formal data", in general indefinite); assign to every coordinate its value by definition;
evaluate every row of the model; compare with a direct formula written from the notes (entrywise for Gram blocks, equations must vanish).
This tests identities, i.e. that the row built by the program is the stated expression in the averages. It does not test signs and constants; these are the statements proved by hand in the other areas (and R3c, R3d).
All runs below use the full list of 2420 pair types (case XYZ), not only the types of the graph.

Graph sets, all new for the case XYZ:
 * g_7: 40 maximal graphs, X, Y and Z non-empty in all 40, no event with fives in both directions; they contain 1543 of the 2420 pair types.
 * covering graphs, simplex/cov.txt: 118 maximal graphs, 60 with X, Y, Z all non-empty, 37 with an event with fives in both directions; 2408 pair types. The first 60 (used in the slower areas): 39 and 17.
 * base/cov.json: 164 maximal graphs, 75 with X, Y, Z all non-empty, 44 with an event with fives in both directions.
 * types/graphs_double.txt: 19 graphs of the XYZ list with an event with fives in both directions; types/graphs_XYZ.txt: its first 40 graphs, exact family set XYZ (the first 6 of them were also run alone).
Not hit by any of my graphs: 12 of the 2420 pair types (rows/missing_profiles.json). For the floors area `ev_all.py` tests all 2420 types with random values; for the swapped area the planted graphs of the predecessors cover 2419 types.

Logs (in rows/logs): base/t_eq.py: base_eq_XYZ; base/t_pos.py: base_pos_XYZ, base_pos_XYZ2; base/t_gram.py: base_gram_XYZ, base_gram_XYZ2; spectral: spectral_XYZ, spectral_XYZ_cov; swapped: swapped_XYZ, swapped_XYZ_cov;
neighbors: nb_build_XYZ, nb_eq_XYZ, nb_rows_XYZ; simplex/run_case.py: simplex_XYZ, simplex_XYZ_cov; simplex/whole.py: whole_XYZ; simplex/corr.py: corr_XYZ; floors: floors_all, floors_rows_XYZ; types/test_rows.py: types_XYZ,
types_XYZ_more, types_XYZ_double; triples: triples_XYZ, triples_XYZ_cov; variance: variance_XYZ.

Are the tested rows the rows of the final model? base, types, neighbors and simplex work on `joint_five.base("XYZ")` itself. For triples, spectral, swapped and floors, which use smaller builds,
`rows/samerows_all.py` translates every row to coordinate names and finds all of them (E, P up to normalisation; G entrywise) among the rows of the final XYZ model: no row is missing
(e.g. 13004 rows of joint_strength.floors, 39859 of joint_screen, 10350 of joint_limits, 3450 blocks of tt_high_residual).

Table. "Values": number of nonzero values compared (for a program that gives one number for several lines, that number). "Deviation": the largest difference in all runs, relative for base, spectral, swapped, neighbors, absolute otherwise.
The table line by line, with the use in both certificates, is `rows/table_full.txt` (283 lines; made by rows/table.py from the logs).

| source file: lines | program | data (XYZ model, 2420 pair types) | values | deviation |
|---|---|---|---|---|
| model.py: 107, 109, 116, 159, 191 | base/t_eq.py | 164 covering graphs | 308114 | 9e-15 |
| model.py: 91, 96, 130 | base/t_pos.py | covering graphs 0-39; covering graphs 40-163 | 121521 | 6e-16 |
| model.py: 160 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 30173 | 2e-16 |
| projections.py: 104, 171, 173, 188, 267 | base/t_eq.py | 164 covering graphs | 173401 | 4e-14 |
| projections.py: 112, 275 | base/t_pos.py | covering graphs 0-39; covering graphs 40-163 | 15191 | 4e-16 |
| projections.py: 274 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 10897 | 6e-16 |
| twice.py: 99, 101 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 8337 | 5e-16 |
| joint_capacity.py: 84 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 984 | 2e-15 |
| joint_covariance.py: 85, 95, 97, 101 | base/t_pos.py | covering graphs 0-39; covering graphs 40-163 | 191555 | 8e-16 |
| joint_covariance.py: 45 | base/t_eq.py | 164 covering graphs | 4273 | 4e-16 |
| joint_covariance.py: 71, 92 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 28797 | 9e-16 |
| joint_density.py: 61, 88, 96, 104 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 12910 | 1e-15 |
| joint_density.py: 55, 60, 80, 87, 95, 117 | base/t_pos.py | covering graphs 0-39; covering graphs 40-163 | 37647 | 6e-16 |
| joint_middle.py: 42 | base/t_pos.py | covering graphs 0-39; covering graphs 40-163 | 22172 | 6e-16 |
| joint_middle.py: 43 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 5543 | 1e-15 |
| joint_middle.py: 82 | base/t_eq.py | 164 covering graphs | 19453 | 5e-15 |
| joint_quotient.py: 102, 174, 175 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 3470 | 3e-15 |
| joint_quotient.py: 91 | base/t_eq.py | 164 covering graphs | 11116 | 8e-15 |
| joint_refine.py: 68 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 4273 | 5e-16 |
| joint_split.py: 26 | base/t_eq.py | 164 covering graphs | 11116 | 3e-16 |
| joint_split.py: 56 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 5558 | 8e-16 |
| unequal.py: 106, 110 | base/t_eq.py | 164 covering graphs | 11116 | 3e-16 |
| unequal.py: 28, 82, 90, 97, 115 | base/t_pos.py | covering graphs 0-39; covering graphs 40-163 | 830716 | 2e-15 |
| unequal.py: 133 | base/t_gram.py | covering graphs 0-39; covering graphs 40-163 | 5558 | 6e-16 |
| joint_angles.py: 34, 47, 77 | spectral/t_area.py | 1 graph; 40 covering graphs; 8 graphs g_7 | 7693 | 1e-14 |
| joint_frame.py: 12 | spectral/t_area.py | 1 graph; 40 covering graphs; 8 graphs g_7 | 49 | 7e-15 |
| joint_limits.py: 28, 57, 65 | spectral/t_area.py | 1 graph; 40 covering graphs; 8 graphs g_7 | 86583 | 2e-11 |
| joint_spectral.py: 142, 150, 152, 156, 167, 168, 169, 177, 241, 242, 243, 252, 270, 285, 316, 319, 321, 362, 390, 391, 396, 409, 410, 411, 413, 484, 507, 568, 583, 666, 668, 687, 689 | spectral/t_area.py | 1 graph; 40 covering graphs; 8 graphs g_7 | 1487199 | 1e-12 |
| joint_spectral.py: 219, 220, 271, 412, 414, 456 | spectral/t_area.py (equations) | 1 graph; 40 covering graphs; 8 graphs g_7 | 23618 | 1e-14 |
| joint_incidence.py: 43, 53, 57, 59, 62, 100, 101, 123, 140, 156, 157, 158, 169, 189, 219, 220, 221, 236, 242, 244, 260, 269, 272, 305, 331, 346, 348, 362, 384 | swapped/compare.py | 20 graphs g_7; 60 covering graphs | 73323 | 8e-15 |
| joint_swapped.py: 83, 90, 96, 98, 99, 100, 132, 135, 172, 174, 180, 206, 209, 259, 262, 264, 288, 290, 292, 297, 313, 358, 363 | swapped/compare.py | 20 graphs g_7; 60 covering graphs | 76231 | 3e-15 |
| tt_high_residual.py: 145, 147, 154, 163, 166, 169, 178, 182, 184, 195, 197 | swapped/compare.py | 20 graphs g_7; 60 covering graphs | 78100 | 9e-15 |
| joint_harmonic.py: 121 | neighbors/compare.py | 16 graphs | 150336 | 1e-15 |
| joint_neighbor_center.py: 57 | neighbors/compare.py | 16 graphs | 76832 | 1e-15 |
| joint_neighbor_frame.py: 58, 145, 203 | neighbors/compare.py | 16 graphs | 326304 | 1e-13 |
| joint_neighbor_projection.py: 154 | neighbors/compare.py | 16 graphs | 313760 | 4e-16 |
| joint_neighbor_root.py: 29, 62, 122 | neighbors/compare.py | 16 graphs | 307776 | 3e-14 |
| joint_neighbors.py: 118, 124, 148, 152, 153 | neighbors/compare.py | 16 graphs | 221408 | 4e-15 |
| joint_rectangle_cov.py: 113, 130 | neighbors/compare.py | 16 graphs | 183520 | 2e-15 |
| joint_rectangles.py: 111, 158, 164 | neighbors/compare.py | 16 graphs | 105968 | 7e-13 |
| joint_tensor.py: 159 | neighbors/compare.py | 16 graphs | 62464 | 1e-13 |
| joint_terminal.py: 81 | neighbors/compare.py | 16 graphs | 60560 | 2e-15 |
| joint_terminal_projection.py: 105 | neighbors/compare.py | 16 graphs | 28800 | 2e-15 |
| joint_corr_any.py: 91 | simplex/corr.py | 158 graphs (g_7, covering) | 2844 | 0e+00 |
| joint_residual.py: 141, 142, 146, 157, 163 | simplex/run_case.py | 118 covering graphs; 40 graphs g_7 | 82230 | 6e-10 |
| joint_scatter.py: 57, 60, 199, 201, 204, 206, 208, 224 | simplex/run_case.py | 118 covering graphs; 40 graphs g_7 | 362309 | 6e-10 |
| joint_simplex.py: 96, 156, 158, 180, 182, 183 | simplex/run_case.py | 118 covering graphs; 40 graphs g_7 | 858154 | 6e-10 |
| joint_simplex.py: 95 | form is one coordinate (norm or energy) with coefficient 1, asserted in simplex/run_case.py | structure | 294 | 0e+00 |
| joint_simplex_energy.py: 120, 138, 163, 189, 224, 260, 266, 274 | simplex/run_case.py | 118 covering graphs; 40 graphs g_7 | 1225887 | 6e-10 |
| joint_simplex_two.py: 62, 78, 98, 101, 105, 113, 114 | simplex/run_case.py | 118 covering graphs; 40 graphs g_7 | 491655 | 6e-10 |
| joint_counts.py: 109, 111, 114, 117, 125, 127, 129, 144, 155, 160 | floors/ev_claims.py | 16 graphs | 4672 | 2e-12 |
| joint_counts.py: 66, 68, 73 | floors/ev_all.py; floors/ev_claims.py | 16 graphs; all 2420 types, random values | 14083 | 3e-14 |
| joint_screen.py: 167, 179, 181, 186, 200 | floors/ev_all.py; floors/ev_claims.py | 16 graphs; all 2420 types, random values | 177631 | 6e-09 |
| joint_strength.py: 17, 39, 58, 67 | floors/ev_claims.py | 16 graphs | 106971 | 8e-11 |
| joint_strength.py: 24, 28, 29, 34 | floors/ev_all.py; floors/ev_claims.py | 16 graphs; all 2420 types, random values | 59020 | 1e-09 |
| joint_strength.py: 31 | floors/ev_all.py; floors/ev_claims.py | 15 graphs; all 2420 types, random values | 70 | 4e-15 |
| joint_cert.py: 64 | form 1 +- x, structure only; |x| <= 1 in types/test_bounds.py and in the text | structure | 3880 | 0e+00 |
| joint_edge_totals.py: 126 | types/test_rows.py | 40 graphs of graphs_XYZ.txt; 19 graphs with a double five | 18785 | 1e-13 |
| joint_five.py: 131, 134, 138, 140 | types/test_rows.py | 40 graphs of graphs_XYZ.txt; 19 graphs with a double five | 74880 | 6e-14 |
| joint_five.py: 181 | simplex/run_case.py | 118 covering graphs; 40 graphs g_7 | 443204 | 6e-10 |
| joint_population.py: 72, 74, 88 | types/test_rows.py | 40 graphs of graphs_XYZ.txt; 19 graphs with a double five | 204620 | 2e-14 |
| joint_defect_pair.py: 34 | triples/check_defect_pair | 40 graphs g_7; 60 covering graphs | 49143 | 6e-13 |
| joint_five_marks.py: 44, 45, 48, 55, 58, 62, 63, 72, 76 | triples/check_marks | 40 graphs g_7; 60 covering graphs | 52760 | 7e-10 |
| joint_triples.py: 51 | triples/check_lists | 40 graphs g_7; 60 covering graphs | 1197 | 1e-13 |
| joint_triples_amplitude.py: 69 | triples/check_amplitude | 40 graphs g_7; 60 covering graphs | 49589 | 3e-13 |
| joint_triples_cycles.py: 31 | triples/check_cycles | 40 graphs g_7; 60 covering graphs | 199 | 7e-13 |
| joint_triples_outside.py: 33 | triples/check_lists | 40 graphs g_7; 60 covering graphs | 1197 | 1e-13 |
| joint_triples_paths.py: 110 | triples/check_paths | 40 graphs g_7; 60 covering graphs | 150596 | 4e-14 |
| joint_triples_private.py: 89, 90 | triples/check_private | 40 graphs g_7; 60 covering graphs | 364399 | 4e-13 |
| joint_triples_stars.py: 64 | triples/check_stars | 40 graphs g_7; 60 covering graphs | 31626 | 1e-14 |
| review_joint_defect.py: 60, 61 | triples/check_defect | 40 graphs g_7; 60 covering graphs | 17570 | 8e-12 |
| review_joint_frame.py: 76 | triples/check_frame | 40 graphs g_7; 60 covering graphs | 253008 | 2e-12 |
| review_joint_total.py: 53 | triples/check_total | 40 graphs g_7; 60 covering graphs | 83749 | 2e-11 |
| joint_list_variance.py: 57, 58 | rest: xyz_variance.py | 8 graphs g_7 | 608 | 6e-14 |

No source was compared only with the value zero, and no run has a mismatch.

Additional whole-model checks on XYZ: all equations of the model on 6 graphs (whole.py: 270774 evaluated, none nonzero), all equations with neighbour coordinates on 4 graphs (7968, none nonzero), 345880 + 164293 equations on the 40 + 19 graphs of types/test_rows.py (largest 3.0e-15).

The same programs on the case YZ (1856 types; graphs with exact family set YZ, i.e. X empty, taken from the 50 such covering graphs, 21 of them with an event with fives in both directions), logs `yz_*.log` and `types_YZ.log`; no mismatch:

| area | graphs | largest deviation |
|---|---|---|
| base, equations / inequalities / Gram blocks | 30 / 12 / 12 | 1.8e-14 / 2.0e-15 / 1.4e-15 (relative) |
| spectral (44 lines with inequalities or blocks, and the equations) | 6 | 1.3e-12 |
| swapped, incidence, tt_high_residual | 12 | 8.3e-15 |
| neighbors | 4 | 1.1e-12 (relative) |
| simplex, scatter, residual, localize | 30 | 1.5e-10 |
| triples, defects, frames, conditional marks | 12 | 2.9e-10 |
| floors | 4 | 9.8e-11 |
| population, presence, edge totals | 12, and 10 of graphs_YZ.txt | 4.2e-13 |

**Repairs of my copies of the predecessors' programs** (none concerns a formula): classes without a root in the graph give zero (triples/rows_b.py, spectral/witness.py, spectral/t_rows.py), because the full list has degree classes that a single graph does not have; a
conversion of bitmasks to neighbour lists; set/frozenset in simplex/corr.py.

**Sources that were only read, not compared numerically with an own formula:** none in the sense of an untested row. Three sources were compared in their form only, because the row is an elementary bound and not an identity:
joint_simplex.py:95 (coordinate >= 0; the coordinates are the norm and the energy of a group, hence nonnegative), joint_cert.py:64 (1 +- x >= 0) and unequal.py:110 (the same statement as unequal.py:106, tested by the same program).

**Limits.** (1) Formal data do not test signs. (2) 12 pair types occur in no graph used here, see above; rows are made by the same loops for all types, so a special mistake for these twelve is unlikely but not excluded by these runs.
(3) The comparison formulas of the areas base, simplex, swapped, spectral, neighbors, triples, floors were written by the predecessors; I ran them, checked the assignment source line -> formula with the recorded origins, and wrote own direct formulas only for
joint_list_variance.py:57,58, R1 and R2.

### R3c. joint_five.py:181 (`localize`) and joint_cert.py:64 (`unit_rows`)

**Statement.** For a root class (o,d) with frequency r: |word| <= r, |inc_A| <= r, |simplex| <= 10r, |simplex_energy| <= 10r, |rect_mix| <= 4r (4532 rows in XYZ); and |word|, |inc_A|, |cross| <= 1 (3880 rows). **Verdict: ok.**
Every coordinate is an average over the uniform root x in A (over both physical orders if the sizes agree) of an indicator of the class times a number v(x). So a bound |v(x)| <= cap at every root gives cap * r. The frequency r is the same for (o,d) and for the reversed order,
as is the coordinate. `root(s,o,d,"r")` creates no new variable (asserted by the program).
Bounds at a root x with p_x <= 1/9, S = N_B(x), R_S = sum of f_u over S (|R_S|^2 = p(S) <= 1), g_u = f_u/|f_u|, z_uy = |<g_u,g_y>|^2:
 * word: <g_x, W g_x> with W a product of projections: at most 1.
 * inc_A: <P_A v, P_A w> with v, w among f_x, R_S, R_T, P_B f_x, P_C f_x, P_C R_S, P_B R_T, P_C P_B f_x, P_B P_C f_x, all of norm at most 1.
 * simplex, Gram entries: 10 <X,X'> with X = sum of f_y over a group or the projection of R_S onto the group: norms at most 1. Split values: 10 |X|^2 <= 10, and the energy 10 sum_{u in S} p_u sum_{y in group} z_uy <= 10 p(S) <= 10.
 * simplex_energy: U = 10 <P_B f_x, X> <= 10/3; D = 10 sum_{u in S} Re<f_u,f_x> sum_{y in group} z_uy, at most 10 * 5 * 1/9 = 50/9; Z = 10 p_x sum_{u in S} z_xu |P g_u|^2 <= 10/9.
 * rect_mix: sum_{u in S} t_u x_u with t = 10p, x_u = 10 Re<f_u,f_x>. As sum x_u^2/t_u = 10 sum |<g_u,f_x>|^2 <= t_x, Cauchy gives at most sqrt(sum t_u^3 * t_x) <= sqrt((10/9)^2 * 10 * 10/9) = sqrt(10000/729) < 4 (10000 < 16*729 = 11664).
 * cross: 10 Re<P f_i, P f_j>, P the projection onto the common neighbours of i and j in one context. i and j have a common neighbour, so they are not adjacent and f_i is orthogonal to f_j. Then <P f_i,P f_j> = -<(1-P)f_i,(1-P)f_j>,
   and with |P f_i| = |f_i| cos a, |P f_j| = |f_j| cos b its modulus is at most |f_i||f_j| min(cos a cos b, sin a sin b) <= |f_i||f_j|/2 <= 1/18. So |cross| <= 5/9.
Nothing depends on the degrees except |S| <= 5 in D (10 * |S|/9 <= 10 for |S| <= 9). Real and complex. The program uses the constants 1, 1, 10, 10, 4 and 1 (checked in the rows of the final model: 524 words, 420 inc_A, 938 simplex, 358 simplex_energy, 26 rect_mix; 996 cross).
Values on three positive examples and random data (types/test_bounds.py): at most 0.89 of the cap.

### R3d. joint_list_variance.py:57,58

**Statement.** Let a = |A| and v(x) = (I - P_A) applied to R_S, R_T, P_B f_x, P_C f_x, P_C P_B f_x, P_B P_C f_x for a root x in A. The block 57 is 100 (a sum_x Gram(v(x)) - Gram(sum_x v(x))), averaged over the physical orders; row 58 is its value at the vector
(3,3,2,2,2,2). **Verdict: ok.** The matrix equals the sum over the unordered pairs {x,x'} of Gram(v(x) - v(x')), hence is positive semidefinite, for real and complex vectors and all sizes. The sum over x of each of the last four vectors is (I - P_A) psi = 0, and
sum_x R_S(x) = sum over u in B of d_A(u) f_u; so only the upper left 2x2 part has a correction, with the terms d_A(u)^2 (p_u - |P_A f_u|^2) and -d_A(u) d_A(u') <P_A f_u, P_A f_u'>, and between B and C d_A(u) d_A(w) (<f_u,f_w> - <P_A f_u, P_A f_w>), as coded.
Own check (`rows/triples/xyz_variance.py`): the sum over all unordered pairs of roots of the Gram matrices of the differences, computed directly. Orders (10,10,11) and (11,10,10), 8 graphs g_7, 592 values, largest deviation 1.5e-15 (block), 5.8e-14 (row 58).
The proof was also checked by the lead.

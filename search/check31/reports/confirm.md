# Area "confirm": last reading of the audit of the (10,10,11) theorem

The authors' programs are in R/search/unequal (R = this repository), mine in ../programs/confirm. "Reader" means one of the reports
expansion.md, tens.md, caps.md, spectral.md, rest.md, which contain the full statements and proofs of the facts E, T, C, S, R.

**Theorem** (JOINT_FIVE.md, "Exclusion of degrees three through five"). For a positive (10,10,11) realization over either field and in any dimension, every maximal
triangle-free extension has an event with at most two or at least six neighbours in some one other context.

## 0. Result

**The theorem stands.** No fact of the five readers is a gap or an error, and no attack of mine contradicts a fact. I found one hole of coverage: eleven source lines (seven families of rows)
that occur in the certificate XZ (one of them also in 34, X, Z) were on no reader's list. They are proved in section 2.2. Section 6 lists what a referee still has to check.

Three kinds of support are kept apart below: *proof* (by hand, or exact integers and fractions), *exact test* (exact evaluation on examples), *numerical* (own optimizer; evidence only).

## 1. Setting and own method

f_i are the weighted events, g_i = f_i/|f_i|, p_i = |f_i|^2 > 0, every context sums to the unit vector psi, J = |psi><psi|. E is a maximal triangle-free extension of the graph of nonzero overlaps.
(T1) not adjacent in E => orthogonal. (T2) i ~ j in E => <g_i|P_Z g_j> = 0 for the third context Z, because i and j have no common neighbour. Both hold also if an added edge carries overlap zero.

*Complex vectors.* Let K_ij = <f_i|f_j>. Re K is again positive semidefinite with the same diagonal, the same zeros and the same row sums p_i over every other context. Real vectors f'_i with Gram matrix Re K
have context sums of norm 1 with mutual products sum_ij Re K_ij = 1, so the three sums are equal. This is a real realization with the same p and with support in the same E. So the theorem for real vectors
implies the theorem for complex vectors. (The readers checked all rows for complex vectors directly; this argument makes that unnecessary.)

*Spectrahedra.* For a fixed graph the matrices K form a spectrahedron: K >= 0, K_ii = p_i, K_ij = 0 off the edges and inside contexts, row sums p_i, sum p = 1. The margin t* is the largest t with K >= t on the
complement of the forced kernel; t* < 0 means that no realization has its support in this graph. For two contexts and an arbitrary third projection P: 0 <= Om <= K, Om_ij = <P f_i|P f_j>, Om_ij = 0 on edges, row sums p_i.
Own barrier solver ipm.py with lower and upper bounds for t* and for linear functionals; on H33 it returns 0 within 2e-8, as it must.

## 2. Task 1: facts that are not simply "ok"

### 2.1 Reader facts
Only E5 and T3f are "out of scope". E5: a pair type with b-5 common neighbours needs five common neighbours in a ten; at degrees <= 5 two events of one context would then have equal lists, which is excluded (section 4),
and the reader's enumeration gives at most four in all other cases, so the rows are empty. T3f: the rows exist only for a degree <= 2. Nothing has to be done for the theorem.

### 2.2 Rows on no reader's list, proved from the code
o = (A,B,C) has the sizes a, b, c. All entries are averages over the physical orders, so every row is a positive multiple of a sum over labelled configurations. A sum of Gram matrices with weights >= 0 is positive
semidefinite; for complex vectors take real parts. Always 1-9p_i >= 0.

**(a) joint_capacity.py:82** (in 34, X, Z, XZ). Triples (y,i,z), y != z in A, i in B a common neighbour. N_C(i) misses N_C(y) and N_C(z) (no triangle), so d_C(i) <= U(y,z) = c-|N_C(y) u N_C(z)|. Hence for every k the
triples with U <= k are among those with d_C(i) <= k. The block is the sum over the triples with d_C(i) <= k < U of the Gram matrix of f_i and u_y = g_i<g_i|f_y> (one pair of slots for each degree class of y) and of u_z (last slot).
Entries: <f_i|u_y> = <f_i|f_y>; summed over z: <f_i|u_z> gives p_i-<f_i|f_y>, <u_y|u_z> gives <f_i|f_y>-|u_y|^2. The last diagonal entry is the sum of all |u_y|^2, because the set of triples is symmetric in y and z.
Scalar rows: the number of triples, 1-9p_i, 1-9p_y, p_y-|u_y|^2. Only triangle-freeness is used.

**(b) joint_five_marks.py:158, 159** (XZ). Root x in a ten A, B the other ten, v in the eleven C, w_v = d_A(v)-3 or d_B(v)-3 (two sides), >= 0; the code refuses degrees < 3 at the eleven. Block 158 = sum_v w_v Gram(P_S psi, P_S f_x), S = N_C(x)-{v}:
entries p(S), p_x-<f_x|f_v>, |P_C f_x|^2-|<g_v|f_x>|^2. Block 159 = sum_v w_v Gram(Q psi, -Q f_x, -Q f_v), the third vector only for v not in N_C(x), Q = 1-P_{N_B(x)}-P_{N_C(x)}. Q is a projection, because events of N_B(x) and
N_C(x) are orthogonal. Entries: 1-p(N_B(x))-p(N_C(x)); -(p_x-2p_x) = p_x; sum_{u in N_B(x)}<f_u|f_v>-p_v; p_x-|P_B f_x|^2-|P_C f_x|^2; -<P_T f_x|P_T f_v>; p_v-|P_T f_v|^2, T = common neighbours of x and v in B. All equal to the code.

**(c) joint_triples_packing.py:97** (XZ; C a ten, h = 4 or 5). Edge x-y, x in A, y in B, d_C(x) = h, d_C(y) = 3, S = N_C(x), K = N_C(y), R = the other 7-h events of C, D_e = 10-90p_e >= 0.
Partners of (x,y) are the x' != x with x' ~ y, d_B(x') <= q and N_C(x') = R plus at most one event of S. (The program asks for 7-h events of N_C(x') outside N_C(x) and at most one common event; N_C(y) misses these 7 events, so d_C(y) = 3 and the 7-h events are R.) The lists are distinct, so two partners meet exactly
in R and have at most one private event each. Let n be the number of partners and q_e the number of partners that miss e in S. In base*binom(j+1,2) - j*linear + pairs the coefficient of D_y and of D_e, e in K, is
binom(j+1,2)-jn+binom(n,2) = (n-j)(n-j-1)/2 >= 0, that of e in S is (q_e-j)(q_e-j-1)/2 >= 0. In the third and fifth row the pair term has only more nonnegative parts. A pair of partners determines R, hence S = C-K-R, hence
x (distinct lists), so no pair is counted for two x; pairs without such an x only add nonnegative terms. Used: no equal lists, all degrees from B to C at least 3, c = 10.

**(d) joint_triples_threshold.py:82, 84, 85** (XZ). x, y in A, v in N_C(y)-N_C(x), t(v) = |N_B(x) n N_B(v)|, r(y) = |N_B(x)-N_B(y)|, u(y) = |N_C(y)-N_C(x)|. Both sums of the program run over the same triples (x,y,v), once from y and once
from v; line 82 is this identity. y ~ v gives N_B(y) n N_B(v) = {}, so t(v) <= r(y): the block "cut k" is the sum over the triples with t(v) <= k < r(y) of the Gram matrices of (psi, f_x, sum N_B(x), sum N_C(x), P_B f_x, f_y, f_v).
Block "edges": sum_v t(v) >= max(r(y),u(y)), because x and v are not adjacent and have a common neighbour, which lies in B (t(v) >= 1), and every i in N_B(x)-N_B(y) has with y a common neighbour v in C, which is not adjacent to x
(no triangle x,i,v). Both use maximality. Scalar rows: p_x, p_y, p_v <= 1/9, p_x+p_y >= (11-a)/9, (9-b+d)/9 <= p(N_B(x)) <= d/9, (9-c+e)/9 <= p(N_C(x)) <= e/9, p_v+p(N_C(x)) >= (10-c+e)/9. All follow from "n events have mass <= n/9".

**(e) joint_triples_witness.py:82, 83** (XZ). x in A, i in N_B(x), v in C-N_C(x), i and v not adjacent. The number m of common neighbours y of i and v (all in A, and y != x) satisfies 1 <= m <= d_A(v) (maximality). The first block has the weights
m-1, the second d_A(v)-m, on the Gram matrices of (psi, f_x, sum N_B(x), sum N_C(x), P_B f_x, f_i, f_v, g_i<g_i|f_x>), which do not depend on y. Products of two different i vanish (one context), so the sums over cells are right. Scalar rows as in (d), with p_x >= (10-a)/9 and p(N_B(x))-p_i <= (d-1)/9.

**(f) review_joint_wedge.py:47** (XZ, k = 9). i, j in one context, alpha = (1-J)g, beta = Sg, S = 2(P_B+P_C)g-g-3<psi|g>psi on these events, s = <Sg_i|g_j>, pi = <Sg_i|Sg_j>. |alpha_i|^2 = 1-p_i, |beta_i|^2 = 1-9p_i, <alpha_i|alpha_j> = -sqrt(p_i p_j).
In a direct sum of two exterior squares let U = (sqrt k alpha_i^beta_j, alpha_i^alpha_j), V = (sqrt k beta_i^alpha_j, -k beta_i^beta_j). Then |alpha_i^beta_j|^2 = (1-p_i)(1-9p_j)-|s|^2, |alpha_i^alpha_j|^2 = 1-p_i-p_j,
|beta_i^beta_j|^2 = (1-9p_i)(1-9p_j)-|pi|^2, and Re<U|V> = k(|s|^2+sqrt(p_i p_j) Re pi), with sqrt(p_i p_j) Re pi = 4 Re(<P_B f_i|P_C f_j>+<P_C f_i|P_B f_j>)-9p_i p_j. Times 100 these are the entries m00, m01, m10, m11, k delta of the code;
the row is 100|U-V|^2 >= 0.

**(g) review_joint_centered.py:122** (XZ). "same": 100 times the Gram matrix of (1-J)(f_i, P_B f_i, P_C f_i, f_j, P_B f_j, P_C f_j), all overlaps with psi being p_i or p_j. "cross" (i in A, j in B): 100 times the Gram matrix of
((1-J)P_C f_i, S f_i, (1-J)P_C f_j, S f_j). With P_B f_i orthogonal to P_C f_i: <P_C f_i|S f_i> = |P_C f_i|^2-3p_i^2; <P_C f_i|S f_j> = <P_C f_i|f_j>+2<P_C f_i|P_A f_j>-3p_i p_j;
<S f_i|S f_j> = 4(<P_B f_i|P_A f_j>+<P_B f_i|P_C f_j>+<P_C f_i|P_A f_j>)-3<f_i|f_j>-9p_i p_j. These are the entries of `cross_base` after `complete`. For nonadjacent pairs the block is the sum over all pairs of a class.

The controls of (b) to (g) also pass on the new realization of section 3.8, which was not available to the authors.

## 3. Task 2: attempts to refute

### 3.1 Two tens (T3a, T3d, R1, R2e, E1, E2)
Largest margin found over graphs between two tens with all degrees 3..5 (about 3500 graphs, random starts and annealing), by number of edges:

    30 -.00122  31 -.00048  32 +.00081  33 +.00114  34 +.00136  35 +.00156  36 +.00172  37 +.00130  38 +.00071  39 +.00047  40 +.00008
    41 -.00071  42 -.00114  43 -.00145  44 -.00177  45 -.00110  46 -.00112  47 -.00116  48 -.00126  49 -.00169  50 -.0026

(the three special regular graphs of 3.2 have margin 0). So "at most 47 edges" is far from the numerical boundary (40).
Configurations that the facts forbid, largest margin found: complete 3x3 block, degrees 3..4: -.0034; complete 3x4 block, degrees 3..5: -.0036; zero 5x5: -.0048; zero 6x4: -.0041; zero 7x3: -.0063 (degrees 2..7: -.0034); equal lists of 3: -.0022, of 4: -.0029.
The 64 feasible graphs found have none of these configurations; smallest v+m = 12 (E1: >= 11), min(3N_2-N_3) = 12 and min(N_2+L_2-3L_3) = 4 (R1: >= 0).

### 3.2 Regular pairs of tens (T3b, T3c): exact
* Completeness of the lists. Own program (aut.c, massf.py): automorphism orders by backtracking over row permutations, pairwise non-isomorphism by a colour-refinement hash and backtracking. 1165 cubic and 121790 quartic matrices, no isomorphic pair,
  sum of (10!)^2/|Aut| = 8302816499443200 and 1289144584143523800, equal to the numbers of labelled matrices from an own recursion over column demands. So both lists are complete.
* Reflection bound. Recomputed in floating point for all classes (reg_float.py): the functional is >= 27 only for 2 cubic and 6 quartic graphs, the same eight; the next values are 26.839 and 26.9951.
* The eight graphs. The eight dual certificates of the reader pass an own exact checker (certs.py), for which I derived the dual inequality again. Own margins: 0, 0 (cubic), -.000133, -.000267, -.000386, 0, -.000418, -.000265.
  The three graphs with margin 0 are realizable in the two-context relaxation, so the splitting of the third context in the reader's proof is really needed.

### 3.3 Nine events facing a ten (T1a, T1b, T2a)
Tenth row replaced by a merged rest without graph conditions; mass of the rest minimized over graphs: 1584 graphs, 1479 feasible, smallest mass .0442 (degrees 2..7: .0475). Claim: > 2431/90000 = .02701. Holds with room; T2a is weaker.

### 3.4 S1: F < 41/20, Q <= 22, 164, 148
* The four comparison inequalities behind S1 were attacked by ascent over triples of subspaces: maxima -1, -1, -2, -4, exactly the claimed values.
* All four conclusions were then maximized over all spectra allowed by the trace, the cost identity sum s^2(3+s) = 8 and the four inequalities (spectra.py). Q: 22.0000. tr F P(S): 164.0001. tr F R(S): 148.0001. The excess is the constraint tolerance 1e-7
  times the multipliers (at the ten active bounds about 520 for 164 and 440 for 148). The maximum is at s = (-3 ten times, 0 sixteen times, 1 twice), where the three values are exactly 22, 164, 148. So these constants are the exact optima of the relaxation.
* Largest eigenvalue of F: s = 1.0980762 = (3 sqrt 3-3)/2 with u = (1, r, r, r), r = (sqrt 3-1)/2, i.e. F = 3(1+sqrt 3)/4 = 2.0490381. Direct ascent over subspaces with an augmented Lagrangian reaches 2.049038. So 41/20 is right and nearly sharp.
* A direct ascent for Q, 164, 148 over subspaces did not converge to the constraint tr(abc') = -1 except at trivial points, so for these three the evidence is the previous item.

### 3.5 S2, S3, S4a
68 graphs, sequential linear optimization over the two-context spectrahedron: smallest d^2 = .358 (S2b: > 1/72 = .0139); largest cosine .874 (S3b: < .9998); 2tr(abab)+tr c'(a+b) <= 6.524 (S4a: 7); Q+2d-22 <= -.0073 and 18+2d^2-Q <= -.0139 (S2a: <= 0).

### 3.6 Caps (C1 to C5)
* C1 derived again: with R_Y, R_Z the sums over the two lists, R_Y, R_Z, psi-R_Y-R_Z are orthogonal and have the products p, p, -p with f_i; Bessel gives p(1/x+1/y+1/(1-x-y)) <= 1. On the new realization the largest left side is .998.
* C2: an event with three neighbours in one ten and three or four in the other: largest p .1078 (29 graphs); on the graph of 3.8 .0865. Claim .1109375.
* C3, C4 at degrees (3,5): 4 feasible graphs in 1868: largest p .0556 (claim .1056), largest 18p+6p(N_T(x)) 2.64 (claim 4). Degrees (4,5): nothing feasible in 1119 graphs, best margin -.0015; **the facts could not be tested there**.
* C5 (any sizes, 38p(S)+33p_c+(128/25) sum binom(h_z,2)p_z <= 16) is the most delicate cap: H33 itself gives 185/12 = 15.417. On the graph of 3.8 the largest value over all 24 admissible roots and all realizations is 15.468 to 15.475.
  Annealing over graphs: seed 1: 439 feasible 85 largest value (lower, upper, event, context) (15.5048, 15.5116, 31, 0); seed 2: 480 feasible 76 largest value (lower, upper, event, context) (15.4735, 15.4803, 31, 0). No violation.

### 3.7 One-step pairs (E3, T2b): inconclusive
From random starts no feasible pair of tens with a one-step pair or a double exchange was found (margins -.0019 to -.0045), the feasible library has none, and the ten of the realization of 3.8 has none. So the bounds 4/25, 73/500, 37/200 could not be attacked numerically.
They rest on the readers' exact integer certificates; 37/200 was certified independently by two readers (areas expansion and tens). There is no sign of a violation: the configurations seem not to exist at all.

### 3.8 The inequalities on a new exact realization
All earlier genuine test examples were H33 and its splits; formal data test identities but not signs. I made a new one: from the graph of H33 with three split events, 1140 annealing steps gave a maximal triangle-free graph of sizes (10,12,14) with 120 edges
whose spectrahedron has an interior (margin 2.3e-5). Rounding the interior point and solving the linear equations exactly gives a rational Gram matrix with denominator 10^6, rank 34, all p between .0048 and .1110 (case.json, exactcase.py). It has no symmetry of H33 in the weights.
51 control programs of the authors, fed with this example (runctl2.py), pass: base model with 6591 variables, 4692 equations, 6437 inequalities, 1450 positive blocks; with the simplex and energy rows 7319 variables, 5066 equations, 7945 inequalities, 1736 blocks;
also the rows of capacity, contacts, neighbours, incidence, quotient, swapped, spectral, residual, scatter, rectangles, paths, lists (balance, frames, means, variance), triples (all eleven programs), wedge, centered, bessel, defect, frame, total, localize.
Equations and scalar inequalities are evaluated exactly, blocks in floating point (smallest relative eigenvalue -1.3e-15). In the programs I only replaced assertions "the scaled value is an integer" by exact fractions; they reflect the small denominators of H33.
control_angles.py stops, as it must: it asserts that the squared cosines are eight times 1/4, which is special to H33 and its splits. control_list_strata.py ran out of time; its rows occur only in the first YZ file.
This tests signs and identities of the general rows at other sizes. It does not test the constants that are special to (10,10,11) (facts T, S, most of C), which are attacked in 3.1 to 3.6.

### 3.9 The theorem itself
Full problem for maximal graphs of sizes (10,10,11) with degrees 3..5: 164 stored graphs of the audit have margins between -.0259 and -.0139; five anneals (1430 graphs) reach -.0129. Nothing comes near 0. This is independent numerical support for the theorem as a whole.

## 4. Task 3: from the eight certificates to the theorem

1. *Domains.* Suppose E has all directed degrees 3, 4 or 5. Let X, Y, Z say whether a five occurs at an event of the eleven, at an event of a ten towards the eleven, at an event of a ten towards the other ten. The eight subsets are exhaustive and are exactly the eight
   domains of joint_five.py; the rows "at least one five" (N_g >= 1) are present for the marked directions; the averages run over both orders of the tens, so "a ten" covers both.
2. *Extension.* A maximal triangle-free extension exists (finite graph). All rows use only T1 and T2, which hold for E, and never "edge => nonzero overlap". Maximality is used in the rows on common neighbours of nonadjacent pairs. E1 is proved for the graph G of nonzero overlaps
   and passes to E, because a zero rectangle of E is one of G.
3. *Merging.* If two events of one context have the same list towards one other context, replace them by their sum. A triangle at the new event y would use a common neighbour z and a neighbour w of one of the two, so it would be a triangle at that one. So the merger is a realization,
   positive because p_i+p_j > 0. In the eleven it has sizes (10,10,10), excluded by Theorem 1.16 of exclusions/14-ten-ten-ten.md (any dimension, both fields, positive probabilities); in a ten it has sizes (9,10,11), excluded because a nine needs at least twelve
   events in both other contexts. So all lists in all eight models are distinct (`minimal=True`).
4. *Positivity* p_i > 0 is used for g_i, for "every event has a neighbour in every other context", and for strictness in E1 and in the merger.
5. *Fields and dimension.* No row uses the dimension. Complex reduces to real by section 1.
6. *Arithmetic.* The weighted sum of the rows is a negative constant plus small residuals; every variable has a bound that follows from the rows. Every certificate 34, X, Y, Z, XY, XZ, XYZ and both YZ files was replayed by three programs (the authors' checker, their second
   program audit_five.py, ../arithmetic.py). The replay of the second YZ file by audit_five.py was missing; I made it (b_yzv.py: all residual coefficients, interval endpoints and the final bound agree). The three programs share the generator of the rows.
7. *Which YZ file.* The readers checked the row sources of the second file (joint_five_YZ_variance.json.gz). The first file (joint_five_YZ.json.gz) also needs joint_list_variance.py:117, 121 (`--strata`), which are on nobody's list. The write-up should cite the second file.

The theorem does not exclude (10,10,11). Events with at most two or at least six neighbours remain.

## 5. Verdicts

* Confirmed by an own proof or an own exact computation: C1, E4.1, T3b, T3c (completeness and the eight certificates), T4a, T4b (n events have mass <= n/9), S5 (the size guards in joint_limits.py:59, joint_strength.py:22-35, joint_frame.py:9, joint_spectral.py:562, joint_neighbors.py:140, joint_neighbor_frame.py:133, joint_path_energy.py:95 were read), R2a (read in the code), logic 1 to 7, and the first and third step of E4.2
  (p(U) <= 1-9p_i from |<Sg_i|psi_U-p(U)psi>|^2 <= (1-9p_i)p(U)(1-p(U)); then 2m <= 9+h; m = 7 would need far degrees 0 or 5 with sum 14).
* Attacked numerically, no violation: E1, E2.1 to E2.5, T1a, T1b, T2a, T3a, T3d, C2, C3, C4 (degrees (3,5) only), C5, S1a to S1d, S2a to S2c, S3a to S3c, S4a, R1a, R1b, R2e.
* Exact test on the new realization: S4d to S4h, R3b (the general rows), R3c, R3d, C8, C9 (rows of joint_triples).
* Proof of the reader read, nothing found, not attacked with success: E3.1 to E3.5, T2b, E4.2 (remaining cases), C6, C7, S4b, S4c, S4i, R2b, R2c, R2d, R3a.
* Closed here: the rows of 2.2 (a) to (g).
* Out of scope and not needed: E5, T3f (E6, T3e, C7 are trivial).

## 6. What a referee still has to check

1. The generator of the rows (about twenty Python modules) is common to all replays. Its rows are proved in words and compared with direct values on formal data, on H33 and its splits, and now on one generic realization, but there is no second, independent generator.
2. Twelve of the 2420 pair types occur in none of the test graphs (../programs/rows/missing_profiles.json).
3. Enumerations: the exceptional pairs of T1 (323 and 3821 in the reader's version, 320 and 3800 in the authors', with slightly different cuts) and the 2398 matrices of T3d with 48 edges (two programs of the same reader). I tested both facts numerically, not the lists.
   The regular lists of T3b, T3c are confirmed twice, with the mass formula.
4. The small exact certificates of E3, C2 to C4, R1, R2e, T2b: short, but computer output; E3, T2b and the case (4,5) of C3, C4 have no numerical cross-check, because no example with the hypothesis was found.
5. The theorem uses the exclusion of (10,10,10), itself a computer-assisted proof.
6. The final text should name the second YZ file and say that only degrees three to five are covered; the notes for 47 edges with degrees >= 6 were not checked and are not needed.

## 7. Programs

ipm.py, lib.py (solver); anneal2.py, annealT1.py, forb.py, makelib.py (two tens, T1, forbidden configurations); certs.py, aut.c, massf.py, reg_float.py (T3b, T3c); s1att.py, s1aug.py, spectra.py (S1); fwlib.py, stage2.py (S2, S3, S4a);
marked.py, capslib.py, rect35.py, anysize.py, c5att.py (caps); fullatt.py, bigreal.py (theorem, new realization); exactcase.py, runctl2.py (exact controls, logs/controls_*.log); b_yzv.py (replay). Every run took less than 100 s.

# Area "caps": upper bounds of single events, of neighbourhoods and of cells; frequency bounds; three lists

Program files are in `search/unequal` unless said otherwise, own programs in `../programs/caps`. Result: **C1 to C9 are all true and applied with the right hypothesis and
constant; no error, no gap.** C4 is proved here by two lines for every case except (five missed, four neighbours), where an integer certificate is needed.

Setting and notation. Three contexts, weighted vectors f_i with sum psi per context, |psi| = 1, p_i = |f_i|^2 > 0, t_i = 10 p_i, real or complex, any dimension.
E = maximal triangle-free graph containing all nonzero overlaps between contexts; "neighbour" refers to E; N_X(i) = neighbours of i in the context X; events that are
not adjacent are orthogonal; an edge may have overlap zero. p(S) = sum of p_i over S, f_S = sum of f_i over S, |f_S|^2 = <psi|f_S> = p(S) for S inside one context.
P_X = projection onto the span of the context X, P_S onto the span of a set S. All products are real parts. Degrees 3..5, sizes (10,10,11).
"facts" = exclusions/14-ten-ten-ten/facts.md (audited): F1 p <= 1/9 (section 1), F2 sizes (section 2: a context of nine needs partners of at least twelve), F6 = section 6,
F10 = section 10 (two tens, third context of any size: s events, 2 <= s <= 8, have at least s+1 neighbours). 30 events are impossible.

## C1. Bound of 10p from the two numbers of neighbours: ok

Statement. i has k neighbours in Y (N events) and l in Z (N' events): 10 p_i <= max of 10/(1/x+1/y+1/z), z = 1-x-y, over 1-(N-k)/9 <= x <= k/9, 1-(N'-l)/9 <= y <= l/9.
Used: profiles.py:17-26 (= joint_density.sector_cap), unequal.py:78-82, joint_density.py:33-39 (then 54, 59, 83), joint_counts.py:65-66, joint_screen.py:16, and as multiplier
"cap - t" in joint_spectral.py:140-141, 299, joint_incidence.py:234, joint_covariance.py:82, joint_swapped.py:166, 178, joint_strength.py:27, 37, joint_limits.py:55, 63.
Proof. x = p(N_Y(i)), y = p(N_Z(i)); the box is F1 for the neighbours and for the N-k others. u = f_{N_Y(i)}, v = f_{N_Z(i)}, w = psi-u-v are orthogonal (no triangle), have the
squared norms x, y, z, and <g_i|u> = <g_i|v> = s_i, <g_i|w> = -s_i, s_i = <g_i|psi> not 0. Cauchy-Schwarz: p_i <= l^2 x + m^2 y + n^2 z for all real l+m+n = 1. No size, field or
dimension enters except through the box. For fixed weights the right side is linear in (x,y), so its maximum over the box is at a corner. Table of weights (exact, c1_caps.py; the corner value
equals the program's value in all 27 cases and is attained inside the box, so the program returns the exact maximum):

| sizes of the targets | degrees | l:m:n | 10p <= |
|---|---|---|---|
| 10, 10 | 3,5 | 8:5:8 | 200/189 |
| 10, 10 | 4,5 | 4:3:6 | 40/39 |
| 10, 10 | 5,5 | 1:1:4 | 20/27 (does not occur, see C3) |
| 10, 11 | 5 in the ten; 3 or 4 in the eleven | 5:8:8 | 200/189 |
| 10, 11 | 5,5 | 3:4:6 | 40/39 |
| all other pairs from {3,4,5} | | 1:1:1 | 10/9 |

Points checked: for the partner j in context B the program takes the targets (a,c) and p.degree(1) = (neighbours in A, in C) (unequal.py:78-79; views (b,a,c) elsewhere). A five into the
eleven alone gives nothing below 10/9, as it must (mass can be 3/9).

## C2. Exactly three neighbours in one context: 10 p <= 710/640 = 71/64: ok

Used: joint_density.py:37-38, joint_screen.py:19-20 and 80, joint_counts.py:26, always for "3 in the degree pair" or for lists of size three. Any sizes, any extension, both fields.
Local system (ROWCAPS.md, line "7"). c in C with N_A(c) = {a1,a2,a3}. Vectors: psi, f_a1, f_a2, f_a3, f_c, B_m = sum of the f_b with N_A(b) n {a1,a2,a3} = m, C_m = the same over C without c,
m = 1..7. Products with psi are the squared norms; different parts of one context are orthogonal; a_i is orthogonal to cells without a_i; b and a member of C with a common neighbour a_i are
orthogonal (no triangle), so B_m is orthogonal to f_c and to C_n if m n n is not empty. Equations: |f_ai|^2 = sum_m <f_ai|B_m> = <f_ai|f_c> + sum_m <f_ai|C_m>, |f_c|^2 = sum_i <f_c|f_ai>
(events with m = 0 do not contribute). All unknowns are products of vectors of norm <= 1.
Check. c2_cubic.py builds this system from the rules just stated (19 vectors, 57 unknowns) and evaluates the integers "cubic" of rowcaps.json.gz with own arithmetic (lin.py): (multiplier)(640 p_c - 71)
+ equations + <L L^T, Gram> = -100000004509987741615 + form with sum of |coefficients| = 873267532405942. So p_c >= 71/640 would give 0 <= -99999131242455335673. A second, separate
assembly (../programs/rows/swapped/cap3.py, rerun) gives the same constant and the same sum; the numerical optimum of the local problem is 0.1109368 against 71/640 = 0.1109375 (../programs/rows/spectral/cap3_sdp.py, rerun).

## C3. Two steps through a ten: 10p <= 132/125, and 10p <= 1013/1000 if the other degree is four: ok

Statement. T a context of ten, x not in T, B the third context, m = |B| - d_B(x), k = d_T(x). If m = 5 then p_x < 132/1250; if moreover k = 4 then p_x < 1013/10000.
Used: joint_screen.py:26-33 (function upper, then rows 164-174; also joint_five_marks.py:43-45). The condition "y != 10: continue" selects T of ten events, m = x - i = |B| - d_B(x), j = k. With degrees 3..5: m = 5 needs |B| = |T| = 10 and
d_B(x) = 5, that is x in the eleven with a five; for x in a ten the third context B is the eleven and m = 6, 7, 8 (default value 2, no bound). So only the entry m = 5 is used, with k = 3 or 4:
k = 5 is impossible, because the five events of N_T(x) would have all their B-neighbours among the five events of B outside N_B(x), against F10. (Indeed (5,5) does not occur at the eleven in the list of types.)
The other entries of the table (m <= 4, m = 3 with j = 1) need a degree at least six: out of scope.
Local system (pair_five.partition with rows (1,*), left (m,*), right (10-k,k)). Groups: x; A-x; Z = B - N_B(x) (m events); B-Z; T-Y; Y = N_T(x) (k events). Orthogonal spans: groups of one context;
x and Z, x and T-Y (definition); Y and B-Z = N_B(x) (no triangle). So maximality is not needed, only m = |B| - d_B(x). For a group g: f_g = sum of its events, R_g = projection onto its span. Rows, each derived again:
 (a) 0 <= 9 p(g) <= n_g for the groups of known size, sum of p(g) = 1 per context;
 (b) Gram matrix of all f_g and R_h f_g (h not excluded for g): <R_g f_i|R_h f_j> = 0 if the spans of g, h are orthogonal; <f_g|R_g f_j> = <f_g|f_j>; for the single event x also <R_g x|R_h x> = 0 for g in B, h in T (no triangle);
 (c) <R_g f_i|f_b> = <R_g f_i|R_g f_b>, and sum over the groups b of one context of <R_g f_i|R_g f_b> = <R_g f_i|f_g>;
 (d) for a group g of known size n > 1 with unit vectors e: the matrix [n p(g), tau_h ; tau_h, diag(tau_h)] - Gram(f_g, R_h f_g) is positive semidefinite, tau_h = p(g) sum_e |R_h e|^2.
     Proof: f_g = sum s_e e with sum |s_e|^2 = p(g); for real c, |sum_h c_h R_h f_g|^2 <= p(g) sum_e |sum_h c_h R_h e|^2, and R_h e, R_h' e are orthogonal for h, h' different (same context, or no triangle);
 (e) (n-1)|v|^2 >= 8 Re<P v|Q v> for v = f_S, |S| = n, P, Q the two other full projections (|(2P+2Q-1)e| = |e| for every event e, then Cauchy); used only for S = T, where it reads 9 - 8 >= 0.
The unknowns are at most 10 in modulus (tau_h <= n_g p(g)).
Check. c34_two_step.py writes these rows with own code, compares every row and every matrix entry of the author's system with them (no difference), and evaluates the integers of mixed_high.json.gz with own arithmetic:
| claim | m, k | constant | 10 * sum of the coefficients |
|---|---|---|---|
| p < 132/1250 | 5, 3 | -99999999975169589248 | 6467906531987650 |
| p < 1013/10000 | 5, 4 | -100000000001931214848 | 4504106164265440 |
| 18p+6M < 4 (C4) | 5, 3 | -99999999999904088064 | 134046638131150 |
| 18p+6M < 4 (C4) | 5, 4 | -99999999999904710656 | 338024762846940 |
c34_real.py: all rows (a)-(e) hold on three genuine realizations (72 choices of x, T; 9000 equations, 648 rows, 288 matrices).

## C4. 5 max(1,m-1) - 9 t_x - 3 sum_{y in N_T(x)} t_y >= 0: ok

That is 18 p_x + 6M <= m-1, M = p(N_T(x)), T a ten, m = |B| - d_B(x). Used: joint_screen.py:182-186 and, multiplied by (number of events of the class - 1) >= 0, joint_five_marks.py:52-58. In the program T is the
context `side` with o[side] == 10, missing = o[3-side] - d[2-side] = m (size of the remaining context minus the degree there), and M = p.inner([0], neighbours(side)) = 10 sum of the p_y over N_T(x), the partner included if it is a neighbour in T: right. Occurring values: x in the eleven: m = 5, 6, 7;
x in a ten: m = 6, 7, 8; k = 3..5, but k <= 4 for m = 5 (C3).
Proof. With L = p(N_B(x)) as in C1: 1/p_x >= 1/M + 1/L + 1/(1-M-L) >= 1/M + 4/(1-M) = (1+3M)/(M(1-M)). Hence
    18 p_x + 6 M <= [18 M(1-M) + 6M(1+3M)]/(1+3M) = 24 M/(1+3M) =: F(M),  increasing in M,  and M <= k/9 by F1.
 m >= 7: F(M) < 6 since M < 1.   m = 6: k <= 5, F(5/9) = 5 = m-1.   m = 5, k = 3: F(1/3) = 4 = m-1.   m = 5, k = 4: F(4/9) = 32/7 > 4, so the simple argument fails (even with L >= 4/9 its maximum is 4.02);
 here the certificate "charge-5-4" of the table in C3 gives 18 p_x + 6M < 4.
So all values that occur are proved, those with m >= 6 and (5,3) by hand. (The certificates for m = 5, 6 and all k were evaluated too, all negative.) On 240 pairs (x,T) of three genuine realizations 18p+6M <= F(M) holds exactly (c123_table.py).

## C5. 4000 r - 950 mass - 825 t - 128 cost >= 0 for a root with three neighbours in B: ok

Statement (SIMPLEX.md, k = 3). c in C with N_A(c) = S, |S| = 3, h_z = |N_A(z) n S| for z in C - c:   38 p(S) + 33 p_c + (128/25) sum_z binom(h_z,2) p_z <= 16. Any sizes, any extension, both fields.
Used: joint_counts.py:141-144 with the root as c, its second context as A, d[0] = 3; mass = 10 p(S), t = 10 p_c, cost = 10 sum binom(h,2) p_z, all averaged with the indicator of the root class; 250 times the statement. The third
context appears through the other order (a,c,b).
Proof. w_1, w_2, w_3 = unit vectors of the plane with products -1/2; e = (1,0), Y_i = (1,w_i). For z in the third context B, respectively in C - c, with T = N_A(z) n S not empty, h = |T|, take v_z = b(1, a w(T)), w(T) = mean of the w_i, i in T,
with a = 1, b = 1, 8/5, 2 (h = 1,2,3) for B and a = 2, b = 2/5, 4/5, 6/5 for C. Then Y_i.v_z = 2 (B), 6/5 (C) for i in T; v_z.v_z' = 0 for z in B, z' in C with disjoint lists; if the lists meet, z and z' have a common neighbour and are orthogonal;
<f_c|f_z> = 0 for all z with T not empty; <f_i|f_z> = 0 for i in S - T; sum_i <f_i|f_c> = p_c. Expanding
    0 <= | e x (psi - (9/4) f_c) + (5/4) sum_{i in S} Y_i x f_i - sum_z v_z x f_z |^2 = 1 - (19/8) p(S) - (33/16) p_c - sum_{z in C-c} P(h_z) p_z,   P(1), P(2), P(3) = 0, 8/25, 24/25 = (8/25) binom(h,2),
and the terms of B have the coefficient 0. Times 16 gives the claim.
Check: c5_simplex.py (all constants in fractions, all 7 x 7 pairs of lists, the expansion on 200 random complex data sets, deviation 7e-15); on three genuine realizations 100 events with three neighbours, largest left side 185/12 < 16.

## C6. Supply bounds for the events of a cell: ok

Statement. Let the n events e of a cell lie in the context V and see exactly the marked events in `bits`. Let W be another context, U the third one. Then 10 p(cell) <= the greedy sum: distribute the n events over list sizes 5, 4, 3 (largest first), at most
N_k on size k, each with the cap 10/9 (k = 4, 5) or 710/640 (k = 3); N_k = number of admissible lists of size k in W; if the n events do not find room the type is impossible.
Used: joint_counts.py:13-50 and 67-68 (rows of the cells, targets separately), joint_screen.py:59-128 (budget = minimum over both targets; valid = the sum of the caps of a context must reach 10), rows joint_screen.py:201-203.
Proof. (i) Two events of one context have different neighbourhoods in W: otherwise there is no path i-y-z-j in either order through W and U (y in N_W(i) = N_W(j), z adjacent to y and j is a triangle), they can be merged, and the result is a realization of sizes (10,10,10) (excluded) or
(9,10,11) (F2). (ii) The list of e contains exactly the marked events of W that belong to `bits`. (iii) An unmarked w in the list cannot be adjacent to a mark that e sees: e, w, mark would be a triangle. (iv) If a mark r lies in U and is not seen by e, then e and r are not adjacent and have by
maximality a common neighbour in W; it is an unmarked event of W that sees r, or the other mark, if that lies in W and sees both r and e. So the list meets the set of the unmarked events of W that see r (joint_screen only: `miss`, with inclusion and exclusion over two marks).
(v) An event with a list of size k has 10p <= cap(k) by C2 and F1; the caps do not decrease with k, so the greedy distribution is the largest possible sum. The bounds lo = 3, hi = 4 (case 34) or 5 are the hypothesis of the case (joint_five.py:57, 60).
Check. c6_supply.py enumerates all subsets of W with own code for every type and cell: the values of joint_screen.budget agree for 24,227 groups (3,031 types; also the group that sees no mark), the values of joint_counts.budget for 30,344 pairs (cell, target). 1,186 groups have
a bound below 10n/9. The singleton terms 2/5 and 25(a-9)//16 and the cap for lists of size two never enter at degrees >= 3. c6_screen.py: an own version of valid/direct removes no type at all at degrees 3..4 and 3..5 and gives the same lists (611 and 2,420 ordered types), so
the caps never exclude a type here; they act only as rows.

## C7. mixed_high_budget / mixed_high_pair / mixed_high_tens / mixed_low_reverse: ok (no content)

Used: joint_screen.py:152-154, joint_five.py:93. c7_rows.py runs the four functions on the model with all 2,420 types of degrees 3..5: no equation, no matrix, no coordinate; the rows are the constants 4, 2 (budget), 1 (pair), 4 (tens), 1, 1, 1 (reverse), all >= 0.
Reason in the code: the summands need a degree >= 7 (budget: max(0, max degree - 6 or 7)), >= 7 or 8 (pair), d-5 > 0 or e+5-11 > 0 or a pair from {6,7} (tens), a degree 1 or 2, or >= c-3 = 8 (reverse). The theorems behind them (MIXED_HIGH_BUDGET.md, _PAIR.md, _TENS.md, MIXED_LOW_REVERSE.md) are not used: out of scope.

## C8. Frequency bounds: ok

Statement. For a coordinate x = average over the roots of 1_d(root) q(root), and r_d = frequency of the class: |x| <= K r_d. Used: joint_five.py:163-181 (rows K r_d +- x), joint_cert.py:55-65 (rows 1 +- x). It is enough that |q| <= K at every root.
S_X = f_{N_X(i)}, g_i = f_i/|f_i|. Families, with the value q at a root i, its bound, and K:
* ("spectral","word",o,d,u), joint_spectral.py:126: q = Re<g_i|u g_i>, u a word in the three projections. |q| <= 1 (product of contractions). K = 1.
* ("inc_A",o,d,i,j), joint_incidence.py:211 (the matrix A itself has the scale 100): q = Re<P_A u|P_A v>, u, v from f_i, S_B, S_C, P_B f_i, P_C f_i, P_C S_B, P_B S_C, P_C P_B f_i, P_B P_C f_i. |S_X|^2 = p(N_X(i)) <= 1, so |q| <= 1. K = 1.
* ("simplex",o,d,h,k,i,j), joint_simplex.py:122: q = 10 Re<X_A|X_C>, X = sum of f_y over a group of events of one context, or the projection of S_B onto the span of the group. Norms <= 1, |q| <= 10. K = 10.
* ("simplex",o,d,side,h,norm or energy), joint_simplex.py:92: q = 10 sum_y |P_y S_B|^2 <= 10 |S_B|^2, or q = 10 sum_y sum_{b in N_B(i), b ~ y} |P_y f_b|^2 <= 10 sum_b |f_b|^2, y in a group of one context. 0 <= q <= 10. K = 10.
* ("simplex_energy",o,d,G,D), joint_simplex_energy.py:31: q = 10 sum_{b in N_B(i)} Re<f_b|f_i> l_b, l_b = sum over y in G of |<g_b|g_y>|^2, 0 <= l_b <= 1. |q| <= 10 sum_b |<f_b|f_i>| <= 10 (p(N_B(i)) p_i)^(1/2) <= 10/3. K = 10.
* (..,G,U): q = 10 Re<P_B f_i|P_G S_B>, |q| <= 10 p_i^(1/2) <= 10/3. K = 10.
* (..,j,Z), joint_simplex_energy.py:137: q = 10 p_i sum_b |<g_i|g_b>|^2 |P_D g_b|^2, D = A or C, in [0, 10/9]. K = 10.
* ("rect_mix",o,d), joint_rectangle_cov.py:33: q = sum_{z in N_B(i)} t_z 10 Re<f_z|f_i> = 100 Re<sum p_z f_z|f_i>, |q| <= 100 (p_i sum p_z^3)^(1/2) <= 100 (1/9 * 1/81)^(1/2) = 100/27 = 3.70. K = 4.
* (o,type,"cross",X), degree30/projections.py:77, only in the rows 1 +- x: q = 10 Re<P_T f_i|P_T f_j>, T = common neighbours of the nonadjacent (hence orthogonal) i, j in the context X. <Pf|g> = <(P-1/2)f|g> for orthogonal f, g, so |q| <= 10 (1/2)(p_i p_j)^(1/2) <= 5/9. K = 1.
(l_b <= 1: P_A g_b and P_C g_b are orthogonal (no triangle), and Bessel for g_b gives |P_A g_b|^2 + |P_C g_b|^2 <= 1.)
Points checked (c8_names.py, cases 34, X, XYZ55, XYZ): these are exactly the families that the two functions select, nothing else starts with these names; every row consists of one coordinate with the coefficient +-1 and K times the frequency of the class (o,d) in the
name of the coordinate (o,d and its mirror image (a,c,b), reversed d, have the same frequency); in case 34 there are 1,612 rows. Coordinates of names that identify a root with its mirror image are averages with the same indicator. The scales of the coordinates agree with the definitions used
in the earlier evaluation of all equations (../programs/rows/types/evalstate.py); its pointwise test (test_bounds.py, rerun) finds the largest |q|/K = 0.89 on three genuine realizations.

## C9. Three lists: ok

(a) Score inequality (joint_triples.py:12-51; also used by joint_triples_outside.py). C a ten, H a set of events y of A with |N_C(y)| = 4 (all of them, or those with d_B(y) = 3), score of a pair as in JOINT_TRIPLES_LISTS.md. Claim: if the C-lists of three events of A lie in seven points, the three scores have a sum >= 0.
Proof (checked): a negative pair y, z has both lists of size four and |S_y n S_z| = 1 (0 is impossible in seven points); its union is all seven points, so |S_x n S_y| + |S_x n S_z| >= |S_x|. x not in H: the two scores are 0, 1, 2 according to 2|S_x n S_y| <, =, > |S_x|, and their sum is >= 2
(either both are equalities, or one is ">"). x in H: 2+2 gives 1+1, one intersection of three or four points and one of a single point give 4-2 (an empty intersection is impossible in seven points), all other cases are larger. Exhaustive own check of all 6,029 patterns of cells and choices of H: minimum 0. In eight points the minimum is -3, so the restriction c = 10 in the program is necessary.
Sum over i in B: R = N_A(i), the lists of R lie in C - N_C(i), at most 10-3 = 7 points; |R| >= 3; sum over the triples of R counts each pair |R|-2 times, so the pair scores in R have a sum >= 0. Multiply by q_i = 1 or q_i = 10 - 90 p_i >= 0 (F1) and add over i.
Program: pairs of A with multiplicity binom(a,2), sum over the common neighbours i in B of q_i = m, or 10 m - 9 (mass of the common cell): right; `chosen` reads d_C and d_B of the two events: right; the correction for |R| = 2 or d_C(i) < 3 is empty at degrees >= 3.
(b) joint_triples_outside.py:9-33. For i in B and v in C keep only the pairs of R whose two lists both miss v. If a kept pair has a negative score, its union is all of C - N_C(i) (exactly seven points), so v is in N_C(i) and is missed by all of R: all pairs are kept and (a) applies; if no kept score is negative the claim is trivial.
Weight 10 - 90 p_v >= 0. The program's factor is the sum over v outside the union U: 100 - 90 - 10|U| + 9 (10 p(U)) = 10(1-|U|) + 9 mass(U): right.
(c) joint_triples_cycles.py:8-31. For y, z in A and common neighbours i, j in B the C-lists of the first pair and of the second are disjoint (triangle), so D(U(y,z)) + D(U(i,j)) <= D(C) with D(v) = 10 - 90 p_v >= 0, D(C) = 10(c-9). Summing over all four-cycles gives
sum binom(m_B,2) D(U(y,z)) <= sum binom(m_A,2) (D(C) - D(U(i,j))). Program: the two sums with binom(a,2) and binom(b,2), order (b,a,c) for the second one; signs right. The two rows are those for {ten, ten} with the eleven as C and for {ten, eleven} with a ten as C.
Check: c9_triples.py (exhaustive (a); 60,000 random families for the sums over R and for (b) with every v, exhaustive (b) for three lists of size four; (c) as an identity "right - left = sum over the cycles of D(missed events)" on 300 random graphs with random weights D >= 0).

## Single-event caps that result at degrees 3..5 (10p <=), recomputed from C1 to C3 and equal to joint_screen.upper (c123_table.py)

order (10,10,11), degrees (other ten, eleven): 3,* : 71/64;  4,3 : 71/64;  4,4 and 4,5 : 10/9;  5,3 and 5,4 : 200/189;  5,5 : 40/39.
eleven, degrees unordered: 3,3 and 3,4 : 71/64;  4,4 : 10/9;  5,3 : 132/125;  5,4 : 1013/1000;  5,5 does not occur.

## Not on this list, seen in the same files (to be covered elsewhere)

joint_counts.py: 8/5 and 73/50 for one-step pairs (lines 72-73, ONE_STEP.md), 1090/711 and 8/5 for five common neighbours (lines 74-75, PAIR_FIVE.md, UNIQUE_COMMON.md), edge counts 28, 30, 47 (lines 78-83, 105-112), no four-regular pair of tens (lines 113-117), far pairs (lines 125, 155), at most one pair with five common neighbours and one one-step pair (lines 126-129, 156-160),
SINGLETON_MASS / NO_SINGLETON_COVER (lines 127, 135; trivial at degrees >= 3); joint_screen.py: the floor 2431/9000 (lines 175-181, 199-200). With the floor for one event of a ten and for two events of the eleven given, the cell version 9000(|V|-9) mass >= 2431 n is right (for the eleven: add the
binom(n,2) pair bounds and divide by n-1, n >= 2).

## Programs (all in ../programs/caps; exact integers or fractions except where "numerical" is said; each runs in a few seconds)

lin.py (own linear forms and evaluation of a certificate; outputs in logs/), c1_caps.py, c2_cubic.py, c34_two_step.py, c34_real.py (numerical), c5_simplex.py, c6_supply.py, c6_screen.py, c7_rows.py, c8_names.py CASE, c9_triples.py, c123_table.py.

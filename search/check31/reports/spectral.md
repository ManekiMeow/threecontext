# Area "spectral": sum of the three projections, overlap budget, principal cosines, constants of the spectral rows

Program files are in `search/unequal` unless said otherwise, own programs in `../programs/spectral`. Result: **S1 to S5 are all true and applied with the right
hypothesis and constant; no error, no gap.** Two remarks matter for the write-up: the spectral bounds of S1 are needed at ranks 9, 9, 10, which the
audited (10,10,10) text does not cover (it treats 9, 9, 9); and the cosine bound S3 cites certificates only for degrees 1 and 2 and for "all degrees
at most three", inside the claim (all degrees 3, 4, 5) the short analytic exclusion of a cubic pair is enough.

Setting and notation. Contexts A, B of ten events and C of c events (c = 11, or arbitrary where "any third size" is said). g_i unit events,
f_i = sqrt(p_i) g_i, sum f_i = psi in each context, |psi| = 1, p_i > 0, phases with <g_i|psi> = sqrt(p_i). E = triangle-free extension of the support;
"neighbour", "edge", "degree" refer to E, an edge may have overlap zero. Only two facts about E are used:
(T1) <g_i|g_j> = 0 for events of different contexts that are not adjacent; (T2) <g_i|P_Z g_j> = 0 for an edge ij and the third context Z (no triangle).
Hence tr(P_A P_B P_C) = 0. a, b, c' = projections off the state, P_X - J with J = |psi><psi|, ranks 9, 9, c-1, and tr(a b c') = -1.
F = a+b+c', S = 2F-3 off the state, S psi = 0, T = S^2, T0 = (2(P_A+P_B+P_C)-3)^2 = T+9J. delta_i = |S g_i|^2 = 1-9p_i >= 0, its sum over a context is
(number of events) - 9. Q = sum of tr(P_X P_Y) over the six ordered pairs, Q/2 = 3 + tr ab + tr ac' + tr bc'. t_i = 10 p_i. Products are real parts.
Real or complex, any dimension. "exact" = fractions/integers.

All algebraic identities quoted below were evaluated on complex data with sizes 10+10+11, triangle-free E, degrees 3..5, some zero edges
(identities.py, 29 identities, largest deviation 5e-13; metric indefinite, so this tests identities only).

## S1. F <= 41/20 and Q <= 22 at (10,10,11); the trace inequalities 164 and 148: ok

Statement (ranks 9, 9, 10, traces off the state). (a) F < 41/20. (b) Q <= 22. (c) tr F P(S) <= 164, P(z) = 53z-170z^3-43z^4+151z^5+50z^6.
(d) tr F R(S) <= 148, R(z) = 29z-100z^3-z^4+84z^5+25z^6.
Used: table joint_spectral.py:29-35 (41 = 20*41/20, 88 = 4*22); (a) in joint_spectral.py:251-254, 366-392, 659-692, joint_quotient.py:173-180, joint_tensor.py:111-152,
joint_neighbor_frame.py:200 (also joint_list_frames.py:78, joint_list_means.py:60, not imported by joint_five.py), always as "41 I - 20 F + 19 J (or a compression of it) is positive semidefinite";
(b) joint_spectral.py:270; (c) joint_spectral.py:568 with 2(191-27r), r = 1; (d) joint_frame.py:12 with 2*148. Source: R/search/audit30/SPECTRUM.md, JOINT_SPECTRAL.md.

Budget. tr F = 28 and tr F S^2 = 4 tr F^3-12 tr F^2+9 tr F = 28+24 tr(abc') = 4. So the eigenvalues s of S satisfy sum s^2(3+s) = 8, and sum (s^2-9) = 4Q-248.
An eigenvalue -u (u >= 0) costs f(u) = u^2(3-u), an eigenvalue v >= 0 costs g(v) = v^2(3+v). Keep the 19 largest eigenvalues (fill up with F = 0, s = -3, cost 0, if
the space is smaller): negative magnitudes x = u_1 >= y = u_2 >= ..., positive parts v_1 >= v_2 >= .... The discarded eigenvalues are -3+m <= -x; e = sum m; they cost at least x^2 e.

Comparison. W = span of the d' largest eigenvectors, d' >= 10. The compressions of a, b, c' to W are positive contractions of rank <= 9, 9, 10, hence lie below projections of W of
rank exactly 9, 9, 10. For the new S' every ordered eigenvalue is at least that of S on W, and the total increase equals the sum of 3+s over the removed eigenvalues (all traces are 28).
For three projections of these ranks (generic position; the general case by continuity of the ordered eigenvalues):
 (i) d' = 19: the kernels of a and b have dimension 10 and meet; there S' = 2c'-3 <= -1. So x >= 1.
 (ii) d' = 19: 1+v_1 <= u_1+u_2+u_3+u_4. Let A1, B1, C1 be the kernels (dimensions 10, 10, 9), K = A1 n B1 (a line). Modulo K the spaces A1, B1 are complementary of dimension 9 and C1 is the graph
   of an isomorphism L: A1/K -> B1/K. Write the top eigenvector z = p+q mod K, H = span(p, L^-1 q), h = dim H <= 2, M = preimage of H+LH. M contains z, has dimension 2h+1 and meets
   A1, B1, C1 in dimension >= h+1, h+1, h. So tr_M(-S') = 2 tr_M(sum of the complementary projections)-3 dim M >= 2(3h+2)-3(2h+1) = 1; z contributes -v_1, the other 2h <= 4 directions at most u_1+..+u_4.
 (iii) d' = 18: a n c' and b n c' contain lines, which span a plane M in ran c'; tr_M S' >= 2(2+1+1)-6 = 2. Removed: e+(3-x). So v_1+v_2 >= x-1-e.
 (iv) d' = 17: the same with two planes, tr_M S' >= 2(4+2+2)-12 = 4. Removed: e+(3-x)+(3-y). So v_1+..+v_4 >= x+y-2-e.
 (v) y < 2. Otherwise put z = x+y-2; f(u) >= 4(3-u) on [2,3]; sum g(v_i) >= 3/4 (z-e)_+^2; x^2 >= 3(x-1) >= 3z/2 pays for e; total cost >= 4(4-z)+3z^2/4 >= 32/3 > 8.

(b) With Delta = sum m(6-m): 4Q = 77+(sum of the 19 kept s^2)-Delta. If x < 2 every kept s^2 is at most its cost, sum <= 8. If x >= 2: for the other entries s^2 <= cost, and for positive ones
cost - s^2 = 2v^2+v^3; with (iii) and convexity the kept sum minus Delta is at most 8+x^2(x-2)-j(x-1), j(t) = t^2+t^3/4 (x^2 >= j'(x-1) pays for e), = 11-(3-x)(3x^2+5)/4 <= 11. So 4Q <= 88.
(S2 below gives Q <= 22-2d for every third size, a second independent proof.)

(a) Assume v_1 >= q = 11/10; g(q) = 4.961. x <= 2: write x = 1+t; f(1+t) >= 2+2t; a second magnitude >= 1 would cost 2 more, too much; so u_2, u_3, u_4 < 1 have by (ii) sum >= q-t, f is convex there, slope
f'(q/3) = 1.7967 < 2, total >= g(q)+2+3f(q/3) = 8+26/1125. 2 < x <= 2.1: f(x)+g(q) >= 8.93. 2.1 <= x <= 3: by (iii) total >= f(x)+g(q)+g(x-1-q) = 8+3(x+1)(31-10x)/100 > 8 (x^2 >= g'(x-1-q) pays for e).

(c), (d) For constants alpha, beta: tr F P(S) = 28 alpha+4 beta-(1/2) sum L(s), L(z) = (3+z)(alpha+beta z^2-P(z)), L(-3) = 0. Take 28 eigenvalues: 18 in [-2, 1.1], the entry -x, nine discarded ones in [-3, -x].
| polynomial, case | alpha, beta | lower bounds of L | result |
|---|---|---|---|
| P, x <= 2.7 | 122, 57 | 364 on [-2,1.1]; 412 on [-2.7,-1]; -1/5 on [-3,-1] | 162.9 |
| P, x >= 2.7 | 159, 1500 | 477 on [-2,1.1]; 11914z-5442 on [0,1.1]; 11914(3+z) on [-3,-2.7]; with (iii) for v_1+v_2 | 164 |
| R, v_1 <= 1, x <= 2.7 | 40, 31 | 231/2 on [-2,1]; 120 on [-2.7,-1]; -1/20 on [-3,-1] | 144.725 |
| R, v_1 > 1, x <= 2.7 | 87, 76 | 261 on [-2,1.1]; L+28z >= 1299/5 on [-2,0], 449 on [1,1.1], 2759/10 on [-2.7,-1]; 0 on [-3,-1]; with (ii) | 146.85 |
| R, x >= 2.7 | 87, 900 | 261 on [-2,1.1]; 6970z-3170 on [0,1.1]; 6970(3+z) on [-3,-2.7]; with (iii) | 148 |

Checked: every polynomial bound and every sum exactly, twice: s1_exact.py (own, Bernstein coefficients with bisection, 39 checks, polynomials read from the programs) and the predecessor's Sturm sequences
(../programs/rows/spectral/poly_exact.py, rerun, 28 checks). The word expansion in frame_trace: equality with the direct trace for exact rational projections (s1_exact.py) and for the finished rows of frame_cut and joint_frame
on the 10+10+11 data (s5_formal.py, 2e-15). (i)-(iv) on 6000 random triples of subspaces, real and complex, generic and nearly degenerate: no violation (s1_num.py). Equality in (b), (c), (d): one line of
ran a n ran c', one line of ran b n ran c' (F = 2, s = 1, cost 4 each) and eight planes with three lines at mutual angle 60 degrees (F = 3/2, s = 0); ranks 9, 9, 10, tr(abc') = -8/8. So these three constants cannot be lowered from the data used; numerical maxima found by the predecessor: Q 22.000000, F 2.049038, 147.99999.
Hypotheses: ranks exactly 9, 9, 10 (positivity: psi lies in each span), tr(abc') = -1 (T1, T2). No dimension, field or degree enters. Verdict: ok.

## S2. Lines of joint_limits.py with 117, 500, 1000, 2000, line 36Q-649 of joint_strength.py, and the four lines of joint_angles.py: ok

Two tens, any third size. d^2 := |a(1+2c')b|^2 (Hilbert-Schmidt) = tr ab-4+4 tr(ac'bc'), which is the quantity d2 of the programs; also d^2 = 4|aEb|^2, E = F-3/2.

S2a. **18+2d^2 <= Q <= 22-2d.** (Q_REFLECTED.md) R1 = 2c'-1, X = 1-c', P = R1 b R1. Then tr aP = 8+d^2, so |a-P|^2 = 2(1-d^2), and the two identities 11-Q/2 = d^2+|X(a-P)|^2, Q/2-9 = d^2+|c'(a-P)|^2 hold
(first one from X R1 = -X, second by subtraction). The second gives Q >= 18+2d^2, and d <= 1. Upper bound: the nine cosines f_i between ran a and ran P satisfy sum(1-f_i^2) = 1-d^2, so f_i >= d. For principal unit vectors
a_i, z_i with f = f_i < 1 and x_+, x_- = values of X on the normalized sum and difference: Re<a_i|(1+2c')R1 z_i> = 3f-2(1+f)x_+ +2(1-f)x_- (mixed terms are imaginary) and this is at most d <= f in modulus,
so x_+ >= f/(1+f) >= d/(1+d). As (a-P)^2 = 1-f^2 on that plane, |X(a-P)|^2 >= (1-d^2) d/(1+d) = d-d^2, hence 11-Q/2 >= d.

S2b. **d^2 > 1/72**, i.e. |aEb|^2 > t := 1/288 (Q.md with inequalities (1), (3), (5), (7) of exclusions/105-overlap-range.md). Assume |aEb|^2 <= t.
 1. |ab|op <= (1+2 sqrt t)/2 (from 2aEb = 2ab+a(2c'-1)b). For i in A with neighbour mass m in B: <g_i|(1+2c')|f_N - m psi> = sqrt(p_i)(1-3m) by T1, T2, so sum_i p_i phi(m_i) <= t, phi(m) = (1-3m)^2/(4m(1-m)); same with A, B exchanged.
    With 9m = deg-D, D = sum of deficits over the neighbours, rho = |3-deg+D|: sum (1-delta_i) rho_i^2 <= 81t = 9/32.
    K = aEba+abEa = aba-a/4+aE^2a has |K| <= (1+2 sqrt t) sqrt t = .06587, and for two events i, l of A without common neighbour in B: K_il = -(3/4) sqrt(p_i p_l)+<E g_i|E g_l>,
    so 12|K_il| >= sqrt((1-delta_i)(1-delta_l))-3 sqrt(delta_i delta_l). For l such pairs among nine events of total deficit eps <= 16/25: |K| >= (l/3-lambda eps/2)/sqrt(8l), lambda = 16/5 (l = 4), 11/2 (l = 9);
    lambda bounds the largest eigenvalue of adjacency + 5/12 degree matrix (Collatz-Wielandt with the vector degree+3/4, degree+1).
 2. 9p_x > 9/20 for all twenty events. Otherwise eps = 9p_x <= 9/20 for the nine others. Two columns with >= 4 of the nine: phi((4-eps)/9)/9 = .00391 > t. So at most one; if it has exactly 4, at least four pairs are missing
    (at most 33 of 36 pairs are covered, and with 33 different ones each point of the four-set still misses a partner), |K| >= .1084. If one column b has >= 5, subtract it: nine pairs remain, norm >= .2077, while the subtracted part has norm
    q_b <= 4t+p_b(5-9m)/(1-m) <= 4t(1+eps(5-eps)/(2-eps)^2) = .0258. Contradiction.
 3. All degrees between the tens are 3 or 4 (else rho >= 1, 9/20 > 9/32), no two events of a ten have the same neighbours in the other (else merge them: a nine facing a ten, against facts.md section 2 (b2) of the audited text, any third size).
    k = number of fours on each side, sigma = deficit of the fours in A, V = sum of rho over the fours in B: V^2 <= 81t(k+1/a) for a lower bound a of 9p, V >= k-3-sigma, so k <= 5.
 4. a can be raised to 11/20: an event x with 9p_x <= 11/20 has at most two mismatched columns (three weigh 2*.45^2 = .405 > 9/32); fewer than two fours missing x leave four missing pairs, |K| >= .0801; so all neighbours of x are fours,
    k = deg x+2 = 5, sigma <= .55, V^2 >= 1.45^2 > 9/32*(5+20/9).
 5. For pairs in A with h common neighbours and s = delta_i+delta_l: sum(1-h) = 15-3k, sum(1-h)s = 3-k+V-2 sigma. On missing pairs 12|K_il| >= 1-2s, so L := sum over h = 0 of (9/10-2s) <= 180|K|^2 = .781. The pairs with h = 2, 3 lose at most 1.30
    (vertex (.45,.45,.10) of the capped simplex) and min(1.30, 4 sigma). k <= 4: L >= .8416; k = 5: L >= 1.0913. Contradiction.
 Exact: s2_exact.py (24 comparisons), predecessor's q_scalars.py rerun (22). Only two tens, positivity, T1, T2 are used; degrees not restricted; real and complex.

S2c. Which bound does each line need?
| line | row | follows from | needs a lower bound of d? |
|---|---|---|---|
| joint_limits.py:28, 1st | defect(s) - 0 >= 0 | 90 * sum of squares, since sign_gap = False (joint_five.py:94); 192 is not used | no |
| 2nd | 500(Q-18)-1000d^2 >= 0 | Q >= 18+2d^2 | no |
| 3rd | 1117(22-Q)-2000d^2-234 >= 0 | = 2000[(1+d0)(11-Q/2)-d^2-d0], d0 = .117; from 11-Q/2 >= d and (1-d)(d-d0) >= 0 | d >= .117, d <= 1 |
| 4th | 500(22-Q)-117 >= 0 | Q <= 22-2d | d >= .117 |
| joint_strength.py:17 | 36Q-649 >= 0 | Q >= 18+2d^2 >= 18+1/36 | d^2 >= 1/72 |
| joint_angles.py:77, 2nd | 29(22-Q)-24d^2 >= 0 | 22-Q >= 2d and 0 <= d <= 1 (58d >= 24d^2) | no |
| 3rd | 72d^2-1 >= 0 | S2b | d^2 >= 1/72 |
| 4th | 1649-75Q >= 0 | Q <= 22-2d < 22-1/75 | d^2 >= 1/72 |
.117^2 = .013689 < 1/72 = .013888..., so S2b supplies everything. The variants for a degree <= 2 (k = 206, low = True) are not called. Verdict: ok.

## S3. Every principal cosine off the state between the two tens is < 4999/5000: ok

Statement. All degrees between the tens in E are 3, 4 or 5; third context of any size. Then the largest cosine s of ran a, ran b satisfies s < 4999/5000, so s^2 < 9997/10000 ((4999/5000)^2 = .99960004).
Used: joint_limits.py:37 (called from joint_five.py:94) -> joint_angles.localize with pair (10,10): lines 34 (moments of the nine squared cosines) and 47 (r u-uvu+(1-r)J >= 0, r = 9997/10000, u, v the two tens in either order).
Sources: TT_PRINCIPAL_SHARP.md, TT_PRINCIPAL_TOP.md, TT_HIGH_FLOOR.md, exclusions/95-cubic-analytic.md. The notes work with the actual support; every step below was checked for a triangle-free extension with edges of value zero (only T1, T2 enter).

S3a. **p > 2413/120000 > 1/50 for the twenty events** (also the constant 12000 t-2413 r in joint_strength.py:24-39, joint_neighbors.py:141, joint_neighbor_frame.py:134; everywhere under the condition a == 10, or o[side] == 10, with two tens present). Fix x in A; signs s_ij = -1 on edges, +1 off edges (i in A-x, j in B), M = Sg diag(q) Sg^T, Sg = (s_ij) (9 x 10).
 sum_j s_ij sqrt(q_j) <g_i|(2P_C-1)g_j> = 3 sqrt(p_i) (T1, T2), so 3 sum_{i != x} sqrt(p_i) <= tr sqrt(M); the left side is >= 8+sqrt(1-9p_x) (concave, p_i <= 1/9). Claim tr sqrt(M) < 1781/200 = 8.905, which gives p_x > (1-.905^2)/9.
 With k_ij = ((s_i.s_j)^2-1)/8 in {0,1,3,6,10}, K = sum k_ij, d_i = sum_j k_ij: K >= 8 (16 pairs of rows of equal parity have products 2 mod 4: 900+16K >= 900+128). K-d_i >= 3: nine columns of even sign parity have a Gram matrix with entries 1 mod 4 and
 square determinant; with at most three entries -3, or one entry 5, in place of 1 the determinant is a square only for the single 5 (205520896 = 14336^2; the nine other determinants recomputed, and the list of graphs with at most three edges is complete).
 In that case h.G^-1.h = 9 and |h_1-h_2| <= 4 give 9 <= (9+8d_i)/8+1, d_i >= 7, K >= 10. Reduction to K <= 10 keeps K-d_i >= 3. So (K, max d) = (8,4), (9,5), (10,7) and tr(M-1)^2 >= (16/81) min(21/4, 67/12, 219/40) = 28/27.
 If the largest singular value is >= 7/5: tr sqrt(M) <= 7/5+sqrt(8(9-49/25)) = 8.90467; otherwise the quadratic majorant of the root at 47/50 gives 8.90465.

S3b. **The cosine.** T_ij = <g_i|h_j> (h_j the events of B), u = sqrt p, v = sqrt q, Tv = u. Assume e = 1-s <= e0 = 1/5000, t = .0283 > 2 sqrt(e0), principal pair alpha, beta: T beta = s alpha, T* alpha = s beta. eps_j = 1-9q_j.
 1. |SA-(B beta)alpha*|^2 = 2-2s-4Re<B beta|P_C A alpha> <= 4e, same with A, B exchanged. The other cosines s' satisfy sum(2s'-1)^2 <= 4e. So G := 4T*T-1-3vv*-(4s^2-1)beta beta* has norm <= t(2+t) < .041 sqrt 2.
 2. For i in A with neighbours N in B, d = |N|, L = sum of eps_j off N, gamma = |beta off N|^2, R = S g_i - conj(alpha_i) B beta, sum |R|^2 <= 4e, Q_i = |P_B g_i|^2:
    p(d-4+L)+(gamma-e)|alpha_i|^2 = |P_N R|^2+Re<R|2 conj(alpha_i) B beta_N-P_B g_i>, the last vector has squared norm Q_i+4(e-gamma)|alpha_i|^2 (both identities tested numerically). |sqrt gamma-sqrt L| <= t, | |alpha_i|-sqrt(delta_i) | <= |R|.
 3. No five: the right side is <= 5e0+t sqrt(1+4e0) = .029312, and p > 1/50. For d = 5 the five missed events have L > .15^2: with the unit columns w_j = (+-sqrt p_r) (sign + on edges), <A w_j|(1-2P_C)h_j> = 3 sqrt(q_j), so m columns of equal degree parity
    have sum of sqrt(1-eps_j) <= sqrt((m+8)/9)+(m-1)sqrt(8/9) (Gram entries at least 1/9 in modulus), and 4+sqrt(1-L) <= 4.98807. Then p+gamma|alpha|^2 > 1/50+(.15-t)^2(.85-t)^2 = .030000. This is the step that covers the fives of the claim.
 4. A four with |R|^2 <= 4e0/K has L < .130, .090, .064 for K = 1, 2, 4 (state component removed, 3 sqrt p v*beta_N = (gamma-e)alpha_i-R*B beta_N; three scalar minima, margins 1.6e-4, 1.0e-4, 1.8e-4).
 5. Some event is a four, because a pair of tens with all degrees 3 is impossible (S3c). k = number of fours (the same on both sides); each captures more than .87 of the opposite deficit 1, each opposite deficit is counted at most four times, so k <= 4.
    x = four with least |R|, so L_x < .13, .09 (k >= 2), .064 (k = 4).
 6. If h_j has no common neighbour with any event of a set H, then with M = q(H), z = v_H/sqrt M: sqrt(q_j M) <= |beta_j||beta.z|+f_j/3, f_j < .041.
    - The six events missed by x have pairwise common neighbours: sqrt(.87)/9 = .1036 > .0893.
    - A degree-3 event j with eps_j < .13 next to a four has at least two such partners: at most 6+c-(c-1) = 7 other events are reached if c of its neighbours are fours, since two fours share more than .74 of the deficit.
    - For k >= 2 no degree-3 event is next to exactly one of x and another four y: sqrt(.87*1.87)/9 = .14172 > .14133 (exact margin 3.9e-4, the smallest one).
    - J = degree-3 events missed by x: |J| >= 5 for k = 1, >= 7-k for k >= 2 (fours have different neighbour sets: merging, facts.md section 2 (b2); so a neighbour of x is a four). Each j in J has only degree-3 neighbours, reaches at most six others, so three partners H_j, all inside N_x.
 7. Summing over J: sqrt((n-L)w/9) <= (sqrt L+t)sqrt(1-w)+.041/3 with w = (2+L_min)/9. For (n, L-range) = (5; 0-.110), (5; .110-.130), (4; 0-.090), (3; 0-.064) the left side is larger by .0164, .0023, .0075, .0075. Contradiction.
 Exact: s3_exact.py (own), cos_scalars.py of the predecessor rerun (24).

S3c. **No pair of tens with all degrees 3** (any third size). Re-derived line by line: no equal neighbour sets (merging). F0 = (<g_i|(2P_C-1)h_j>) is a contraction, equal to -T on edges. With g_j = Re F0_ij sqrt(q_j/p_i), H the 0/1 matrix, G = 2+J10-HH^T, r = number of -1 in row i:
 sum p_i(2|g_i|^2+|Hg_i|^2-5) <= 0 and, by Cauchy-Schwarz after centring, (63/26)(2|g|^2+|Hg|^2-5) >= l_i := (26/7)(1+r)^2/D_i-1, D_i = 26/7+10r/7-20r^2/21-(G^3)_ii/2. If a pair of rows shares two columns, any nine l_i have positive sum (table 29/9, 17/9, 11/9, 32/7;
 stars 2*35/43-5*28/93, 3*35/43-6*7/20, 35/43-3*7/33, all > 0), against p_i <= 1/9. Otherwise equality holds everywhere: p = 1/10, T = H/3, F0 real orthogonal, so (5+x)^2(2-x) = 36 on G off the constants, G^2+G = 2+J10, A*(2P_C-1)A = (J10+G-4)/9.
 For an event of C with support Y in A the block [Y,Y] of this matrix is singular without positive eigenvalue, so Y is an independent four-set of G; then no event of C covers an edge of G, but the corresponding entry of A*P_C A = (1+(J10+G-4)/9)/2 is 1/9, not 0. Contradiction.
 Checked: all scalars exactly; the possible Y by enumeration of all 1023 subsets; as support the inequality with the exact D_i for the predecessor's 671 cubic pairs without equal neighbour sets (all sides with a repeated pair have positive nine-sum).

Remark. The note excludes actual degrees 1 and 2 and "all degrees <= 3" by Theorem 3.22e (integer certificates) and SIMPLEX.md. Inside the claim (E has degrees 3..5) these are not needed. The stronger floor 2431/90000 of joint_limits.py:46-65 is not needed for S3 either. Verdict: ok.

## S4. Constants that are not plain expansions of a square: ok

In the two residual modules and in the word blocks no other nontrivial constant occurs; every numerical entry of the lines below was derived again by hand. Items marked * were also tested by own programs (identities.py,
residual_ident.py, s5_formal.py, s4_exact.py). For the algebra of all other rows of joint_spectral.py I rely on the recorded comparison of the predecessor (../programs/rows/spectral/t_area.py), which was not rerun here (it was in the area "rest").

S4a. **7** in joint_angles.py:77, first line (14-4 tr(abab)-2 tr c'(a+b) >= 0): 2 tr(abab)+tr c'(a+b) <= 7 for two tens, any third size. Principal lines a_i, b_i of the tens with cosine s; P, M = values of c' on their normalized sum and
 difference; t_i = 1/4+s(1+s)P-s(1-s)M = 1/4+2s<a_i|c'b_i>, sum t_i = 9/4+2 tr(abc') = 1/4; W_i = (1-s^2)(P+M-1), sum W_i = tr c'(a+b)+tr ab-7. Claim (s^2-1/4)^2+W_i/2 <= (9/4)t_i: both sides are affine in (P,M) in [0,1]^2, and the slack
 at (0,0), (0,1), (1,0), (1,1) is 9/16-(s^2-1/4)^2+(1-s^2)/2, (s-1/2)^2(9/4-(s+1/2)^2), (s+1/2)^2(9/4-(s-1/2)^2), s^2(11/2-s^2), all >= 0 on [0,1]. The sum over the nine pairs is the claim. (Needs nine cosines, that is two tens; numerical maximum 7.000000.)
S4b. **10/9** in joint_spectral.py:571-583 (rank_cut): tr((c'Tc')^2) >= 10/9 for C of eleven events against the two tens. Row: 9*100 tr((c'Tc')^2)-1000 >= 0, tr(..)^2 = sum over i in C of (1-9p_i)^2+B_i, B_i = |P_C T g_i|^2-(1-9p_i)^2.
 On ran c' one has S = 2D-1 with D = a+b. If x lies in the spectral space of D for the open interval (0,1) and b x = 0, then D x = a x and <x|D^2 x> = |a x|^2 = <x|D x>, so x = 0; hence that space has dimension <= rank b = 9. So on the ten-dimensional ran c' the compression of T = (2D-1)^2 has at least one
 eigenvalue >= 1; its trace is 11-9 = 2. The minimum of the sum of squares is 1+9(1/9)^2 = 10/9. General formula in the program ((a-m)(m-1)+(m-9)^2)/(m-1) with a = 11, m = 10; it is applied only for a > min(b,c), b <= c, i.e. order (11,10,10).*
S4c. **8/45** in joint_spectral.py:169 (16f-9(l+j)+54 path >= 0): for two events i, j of one context and the other contexts Y, Z: p_i+p_j-6<f_i|P_Y P_Z f_j> <= 8/45. Y_i = (P_Y f_i, P_Z f_i, P_Y f_i+P_Z f_i-f_i), Y'_j = the same with Y, Z exchanged;
 M1 = ((728,387,621),(387,206,330),(621,330,530)), M2 = ((8,63,39),(63,530,330),(39,330,206)) are positive definite (leading minors 728, 199, 44 and 8, 271, 116), and M1.Gram((1-J)(Y_i+Y'_j))+M2.Gram(Y_i-Y'_j) = 736(D+6h-45D^2/8), D = p_i+p_j, h = the path product.
 So D+6h >= 45D^2/8 >= 2D-8/45. Any sizes, both fields. Exact, and on the data.*
S4d. **1/4** in joint_spectral.py:150-152: |<g_j|P_X g_i>|^2 <= 1/4 for orthogonal g_i, g_j, because 2P_X-1 is unitary. The program uses it only for pairs that are not adjacent. True.
S4e. Word blocks, joint_spectral.py:390-414. Two principles. (1) A positive operator is at most its trace: P_X T P_X kills psi and has trace |X|-9, so (|X|-9)(P_X-J)-P_X T P_X >= 0 (line 396, constants size-9 and 18-size after T = T0-9J). (2) T0 has diagonal 1 on every event
 (<g|T0 g> = 1+8<g|P_Y P_Z g> = 1), so T0 <= n on the span of n orthonormal events; applied with n = d_Y(i) (vector P_Y g_i), n = |Y|-d_Y(i) (vector P_Y P_Z g_i), n = d_Y(i)+d_Z(i) (both neighbour sets together, orthonormal by T1); T has trace d-9m on the d neighbours
 (m their mass): line 411. Line 412 and 414 are the expansions 10<g|T0 P_X P_Y g> = 9t+10k+10q-9w and |T g|^2 = |P_X T g|^2+rest. Lines 391, 254, 692: 41/20 of S1. The branch count == 1 (lines 406-407) needs a degree 1: out of scope.
S4f. Trace identities, joint_spectral.py:271-285. **540**: the sum over the six orders of tr(P_X T P_X P_Y) is Q-54+8 X, X = sum of tr(P_X P_Y P_Z P_Y P_Z) (54 = 6*9 from T = T0-9J); together with <Tg|P_X P_Y g> = k+(1-9p)q this is 10k-9w-80X+540 = 0.*
 **243** = 3*3^4: tr(P_A+P_B+P_C)T^2 = 31-243+16Q-16D-32C+80X.* 200 FT^2-Y = 200 sum over X of |(1-P_X)T P_X|^2 >= 0.
S4g. Pair charges, joint_spectral.py:474-521: over the partners j of a set W of w events in a context, sum delta_j = w-9 mass(W), whole context b-9 (b = 10 or 11, true size of that context); entries s_ji = <g_j|T g_i> from
 P_Y T0 P_X = -3P_Y P_X+4P_Y(P_X P_Y+P_X P_Z+P_Z P_Y)P_X (checked exactly).* Each block is a Gram matrix with the weights delta_j; no further constant.
S4h. joint_residual.py: for x in A and Z = N_B(x) or its complement in B, R_Z(x) = sum over b in Z of Gram(Q_b f_b, Q_b(psi, f_N_B(x), f_N_C(x), f_x)), Q_b = 1-sum over the neighbours y of b of |g_y><g_y| (a projection, T1). The expansion with the counts h_y = |N_B(y) n Z|,
 the four partner columns (y = x: all sqrt p_x; y in A; y in N_C(x); other y in C), the double count of the A-energies: verified on the data for all six orders.* Inequalities: |u_y|^2 <= h_y * energy (Cauchy), applied separately to N_C(x), to its complement and, for y = x, replaced
 by the exact energy. All constants are true cardinalities (|A|-1, |C|, d_B, |B|-d_B, common neighbours) or the common denominator lcm(1..|B|). swap_key keeps the true degrees of y; only the class label of x is clipped to [3,4], which merges fours and fives in a sum of positive
 matrices and is harmless. No size or degree hypothesis.
S4i. tt_high_residual.py, including **the rescaling by 1-9p**. Cells of i: N = (f_N_Y, f_N_Z, psi-f_N_Y-f_N_Z), Z = 3(P_Y f_i, P_Z f_i, -(f_i-P_Y f_i-P_Z f_i)); different cells are orthogonal, <N_l|Z_l> = 3p_i, so with R = N-Z: sum|N|^2 = 1, sum|Z|^2 = 9p_i, sum|R|^2 = delta_i,
 sum<R|Z> = 0. For a partner in Y the cells Y and 0 are merged (cell 0 minus cell Y), product 6p_i; this is the factor (4-k), k = 3 or 2 cells. Block: Gram matrix of R_il/sqrt(delta_i), 10 sqrt(delta_i) R_jm, 10 sqrt(delta_i) Z_jm. Weights in the program: 100 delta_i delta_j,
 100 delta_i 9p_j, f = 30t_j-27t_i t_j = 100 delta_i 3p_j: right.
 Events with p_i = 1/9: delta_i = 0 means S g_i = 0 and sum|R_il|^2 = 0, so all R_il = 0 and all weighted entries of the block vanish; the only free entries are the diagonal ones of the source list, set to 1/3 each (1/3 and 2/3 after merging). The block is then diagonal and positive,
 the source entries sum to 1 as in split(), and all equations of matches() hold with L = 1/3 because they only multiply L by neighbour counts and L is the same for partners in the own context and in Y. So the averages over all pairs satisfy every row; no division by zero is hidden.
 The complementary block divides by 1-delta_i = 9p_i > 0 (positivity) and its source entry is |P_Z g_i|^2. The constants of matches(): 10(a-10)m+9y (sum of delta over the other events of the ten or eleven is a-10+9p_i), b-9, 10d m-9 MM': right for a, b in {10, 11}.
S4j. Positivity of the remaining spectral blocks. joint_spectral.py:142 products of two cap shortfalls; :156, :168, :177 Gram matrices of the pair; :167 Cauchy 100(delta_i delta_j-|s_ji|^2) >= 0; :241-252 root Gram matrices and q q' >= 0, q(1-q-q') >= 0
 (P_Y g, P_Z g orthogonal by T2); :316-321 (pencil) Gram matrix of P_Y g, P_Z g, g-P_Y g-P_Z g, P_Z P_Y g, P_Y P_Z g, sqrt(10t) psi with the weights t and cap-t, and Gram of z, tz, sqrt(10t)(1-R)psi, R = projection onto the neighbours in Z, R z = 0 by T2;
 :362 (partners) Gram matrix of the projections to the own context with the partners summed in groups; :484, :507 differences delta_j |xi|^2-|<S g_j|xi>|^2 >= 0 for xi orthogonal to psi. Constants: only 9, 10, 100 from T = T0-9J and t = 10p. The caps themselves are area "caps" (C1-C3).
S4k. Ranks: 9, 9, 10 enter S1; nine cosines (joint_angles.py:14, min(o[:2])-1 with o = (10,10,11)). joint_frame.py: 148 is S1(d). SCALE (joint_spectral.py:71-90) only fixes units; all coordinates are <= 1 in modulus (t <= 10/9, M <= 10, |Tg| <= 3).

## S5. Is a bound for two tens applied to a pair (10,11) or to the order with the eleven first? No: ok

| call | arguments | contexts the row speaks about |
|---|---|---|
| joint_five.py:94 -> joint_limits.py:26-33 | o = (10,10,c), c = the size that is not 10 | tr ab, tr ac'bc', Q with a, b the two tens (average over their two orders) |
| joint_limits.py:37 -> joint_angles.py:23-47 | pair (10,10), third size 11 | tested projections: orders (10,10,11) with letters (a,b), (b,a); order (11,10,10) with letters (b,c). Always the two tens; the order with the eleven first only means that the root event lies in the eleven, which is correct |
| joint_five.py:88 -> joint_angles.py:67-84 | requires exactly two tens; o = (10,10,c) | the two tens; low = False |
| joint_strength.py:12-39, joint_limits.py:46-65 | tests a == 10 or o[side] == 10 | events of the tens only (for the eleven a separate line for two events, area "floors"); the same guard at joint_neighbors.py:140, joint_neighbor_frame.py:133 |
| joint_spectral.py:571 | acts only for (11,10,10) | the eleven against the two tens, as S4b requires |
| bounds, frame_cut, joint_frame | sorted sizes (10,10,11) | symmetric in the three contexts |
Test (without the floor lines joint_limits.py:41-65 and joint_strength.py, whose size conditions were checked by reading): the row builders were run on a recording stub; the recorded names were evaluated (1) on random projections with the right ranks (s5_args.py) and (2) on the three triangle-free 10+10+11 data sets with their true degree classes (s5_formal.py), and compared with formulas in which
A, B are the tens and C the eleven: joint_limits.py:28, joint_angles.py:34, 47 (16 to 18 blocks), 77, joint_spectral.py:568, 583, joint_frame.py:12 all agree (largest relative deviation 2e-13). The call localize(.., 79, 100) and lower_atom occur only in joint_cert.py, not in the eight certificates. Verdict: ok.

## Programs (all in ../programs/spectral, output in logs/; each runs in a few seconds)

s1_exact.py 39 exact checks; s1_num.py comparison inequalities on 6000 random triples; s2_exact.py 24; s3_exact.py 29 (argument: ../rows/floors/reg3.txt); s4_exact.py 15; identities.py 29 identities on 10+10+11 data; residual_ident.py expansion of joint_residual.py;
s5_args.py, s5_formal.py row builders on a stub. Rerun from the predecessor: poly_exact.py (28), q_scalars.py (22), cos_scalars.py (24), all true.

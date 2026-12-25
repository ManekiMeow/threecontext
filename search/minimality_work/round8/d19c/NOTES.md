# d19c NOTES (round 8): dimension 19, rank-independent constraints and degree one

START: Fri Dec 25 12:03:42 UTC 2026
DEADLINE: Fri Dec 25 13:33:42 UTC 2026 (90 minutes working time)

## Log
- 12:03 started; reading CONTEXT2-8, exclusions/13 statements 3.52-3.104, round7 d19b notes.
- 12:03-12:14 read CONTEXT2-8, exclusions/13 (3.53, 3.73, 3.82-3.83, 3.89-3.94, 3.100, Section 9), round7/d19b
  NOTES + verify-d19b VERDICTS (KF19, DEG1-KF, DEG1-LINE, PRIOR-COLID, DEG1-COL, DEG1-NB all verified).

## entry 1 (12:14): idea (1) is provably blocked by the projection model (to be checked numerically)
Claim (DEAD END, with proof): every inequality obtained by combining KF19 (any T), Lemma 3.73(d), Prop 3.100(d),
sigma_XY >= 0, Lemma 1.1, sum_X u = 1, tr(A'B'C') = -1 and the moment identity is satisfied by the projection model
of exclusions/03 (d = 19, nine copies of one real line triple beta, gamma (<beta|gamma> = 1/3), alpha || beta - gamma;
all c = 1/10; E = +-1/6 on W). There r_X = 9 for every context (E invertible on W) and the principal cosines are
1/3 (B,C) and 1/sqrt3 (A,B), (A,C): no cosine 1/2. Hence no such aggregated SDP certificate can bound r_X below 9
or force a single half-cosine. A bound on r_X must use the zero pattern (graph) of the events.
Plan: check all ingredients on the model (script pm_check.py), then work on degree one (idea 3).
- 12:16 pm_check.py / pm_check.log: projection model verified: r_X = 9 (all three contexts), cosines 1/3 (BC),
  1/sqrt3 (AB, AC), sigma = 0, 0.196, 0.196; Lemma 1.1, Lemma 3.73(d), KF19 identity and inequality for all |T| <= 2,
  Prop 3.100(d), tr(A'B'C') = -1, moment identity: all hold (errors <= 1.3e-15). Entry 1 is a valid DEAD END.

## entry 2 (12:25): uncovered pairs of near-rigid events (new local SDP), degree-one corollary
* Exact identity (any realization): for x != x' in X, w = w_x, h = E g_x, D = Pi_Y - Pi_Z,
  <g_x|Pi_Y|g_x'> = (3/4)s s' + (1/2)<w|E|w'> + (1/2)(<h|D w'> + <D w|h'>)   [Pi_Y = (1 + S + D)/2, Sw = Ew - w/2,
  SD + DS = 0]. A Y-uncovered pair (no common Y-neighbour) therefore needs E-mass on x, x'.
* sdp_unc.py: local Gram SDP of round6/d19/cert_path.py (psi, x^, x'^, Pi_Y x^, Pi_Z x^, Pi_Y x'^, Pi_Z x'^) with the
  hypothesis <Pi_Y x^|Pi_Y x'^> = 0: max c + c' = 0.216000 (= 27/125), attained at c = c' = 0.108, i.e. u + u' >= 0.056.
  Sanity: no hypothesis 2/9; G36 = 0 gives 0.177661 (R6-ORD); doubly uncovered gives 1/5 ((U1)).
* Consequence (degree one, d = 19): sum_{A-a} u = 9 c_a; if 9 c_a < 0.056 every pair of A - a has a common neighbour
  in B and in C. Covers the regime rho <= 0.045 (there c_a <= 0.045/9 = 0.005). Next: exact rational certificate.

## entry 3 (12:28): UNC-PAIR certified; checks; degree-one corollary DEG1-COVER
* cert_unc.py / cert_unc.json / cert_unc.log: exact rational certificate (17 relations of the local model + the
  hypothesis G35 = 0, multiplier -12967/10000), S = MU E00 - E11 - E22 - sum lam_k A_k positive definite by exact LDL^T
  (7 positive pivots, smallest 3.1e-4) for MU = 2163/10000. Hence (any realization, any dimension, any context sizes):
     c_x + c_x' < 2163/10000 + (12967/10000) s_x s_x' Re<g_x|Pi_Y|g_x'>       (UNC-LIN)
  and if x, x' have no common Y-neighbour (or just Re<g_x|Pi_Y|g_x'> <= 0): u_x + u_x' > 533/10000 = 0.0533.
* check_unc.py / check_unc.log: 21 rlz.py realizations, 10296 (pair, Y) cases: the identity for <g_x|Pi_Y|g_x'> to
  1.3e-15; the 17 local relations on the actual Gram matrices to 7e-16; (UNC-LIN) max of LHS - RHS = -6.1e-3 (H33-type
  rigid pairs are the tightest: 2/9 - 0.2163 - 1.2967/108 = -0.0061); 3165 Y-uncovered pairs, min u + u' = 0.123.
* DEG1-COVER (d = 19, N_B(a) = {b}, 9 c_a < 0.0533, in particular c_a <= 0.045 c_b): every pair of A - a has a common
  B-neighbour and a common C-neighbour [sum_{A-a} u = 9 c_a]. With DEG1-NB (n = |N_A(b)| = 4 when rho <= 0.045): the
  9 events of B - b cover >= 33 pairs of A - a, so some y != b has |N_A(y)| >= 4 (sum_{B-b} [C(n_y,2) - 3] >= 6);
  some z in C has |N_{A-a}(z)| >= 4. Locally such events are NOT excluded (column identity allows c_y up to 1/9 when
  U_y ~ 9 c_a); closing needs the two-sided pair masses (rigid value 1/12 per pair), i.e. an R6-MIN-type count.

## entry 4 (12:32): analytic (hand) version of UNC-PAIR and the general near-rigid covering corollary
* UNC-PAIR(a) [PROVED, hand proof; constants certified by interval arithmetic in unc_hand.py / unc_hand.log]:
  any realization, x != x' in a context X, Y another context: if u_x + u_x' <= T = 9/200 then Re<g_x|Pi_Y|g_x'> > 0,
  so x, x' have a common neighbour in Y (and in Z). Proof: from the identity
  2<g_x|Pi_Y|g_x'> - (3/2)s s' = <h|(1/2 + D)w'> + <(1/2 + D)w|h'>, Re<..> <= 0 gives
  (3/2) s s' <= eta A(u') + eta' A(u), eta = sqrt(u)/2 = |h|, A(u) >= |(1/2 + D)w| with
  A(u)^2 = om^2 + om eta - eta^2 + 2 eta sqrt((3/4)om^2 + om eta - eta^2), om^2 = |w|^2 = (8 + u)/9;
  A increasing on [0, T]; (sqrt u + sqrt u')/2 <= sqrt(2T)/2; (1-u)(1-u') >= 1 - T; and
  sqrt(2T)/2 A(T) = 0.1620961 < 0.1628735 = sqrt(1 - T)/6.  (Exact threshold of this analytic form: 0.04842,
  unc_analytic.py; the SDP threshold is 0.056, certified 0.0533 in cert_unc.py.)
* NR-COVER [PROVED]: any realization, A a 10-event context, a in A with c_a <= 1/200 (u-mass of A - a is 9 c_a <= T):
  every pair of A - a has a common neighbour in each other context Y; hence sum_{y in Y} C(|N_{A-a}(y)|, 2) >= 36,
  and if every y has |N_{A-a}(y)| <= 3 then |Y| >= 12 (robust form of the counting of Theorem 1.2).
  Computer-assisted extension: c_a < 533/90000 = 0.005922.
* In d = 19 (|Y| = 10, Theorem 3.94: c > 1/326): an event of probability <= 1/200 (resp. < 0.00592) forces, in each
  other context, an event with >= 4 neighbours among the other nine events of its context.
  Degree one with rho <= 0.045 (c_a <= 0.005, n = |N_A(b)| = 4): sum_{y in B - b} C(n_y, 2) >= 33.

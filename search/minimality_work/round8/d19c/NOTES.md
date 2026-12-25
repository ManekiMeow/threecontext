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

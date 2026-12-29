# r2close NOTES

START: 2026-12-25 19:34:25 UTC
DEADLINE: 2026-12-25 21:14:25 UTC (100 min working time)

Direction: close the rank-two window (r=2, n_t in {5,6}, all cross-degrees <=3).

## Log

### entry 1 (19:58 UTC) reading done; plan
Read CONTEXT2-9, exclusions/13 (3.89, 3.90, 3.95, 3.96, 3.98, 3.99, 3.106, 3.107, 3.111-3.113), round8/r2gap/NOTES.md,
verify-r2gap/VERDICTS.md. Setting and notation of Prop 3.112 (U_1, L, Gamma, J, G = Gamma^*Gamma, eps = tr G, X = (sqrt3/4)Gamma,
H*_Y = P_L P_Y1 P_L - 1/4, H_Y = (3/4)G + H*_Y, V = span(phat) (+) R_1 contains L, B_1, C_1).
Observation O1 (compression; to be proved): in Prop 3.112(h) the operator J W_LL J^* + W_B1 - mu Lam_1 on R_1 is the compression
 P_R1 (iota W_LL iota^* + W_B1 - mu Lam^V) P_R1 of an operator on V (iota: L -> V inclusion, Lam^V = P_L P_B1 + P_B1 P_L), so
 tr(...)_+ <= tr(iota W iota^* + W_B1 - mu Lam^V)_+ : the tilted dual bound = UNTILTED dual bound of the pair (L, B_1) of 2-dim
 subspaces of V (the pair of Lemma 3.98) + tilt terms (3/4)tr(W_LL G) - (3/4) mu eps + (sqrt3/2)||Gamma(1-W_LL^2)^(1/2)||_1.
Observation O2: (sqrt3/2)sqrt(m eps) a - (3/4)(mu-1) eps <= m a^2/(4(mu-1)) for all eps >= 0: the tilt correction is bounded
 UNIFORMLY IN EPS if the multiplier mu > 1. So eps disappears as a parameter. Plan: test numerically whether a box-wise
 certificate "lambda*theta_AB + untilted dual + uniform tilt correction < (7/12)(2+lambda)" can exist (lambda >= 0 weights D_AB).
### entry 2 (20:24 UTC) LEMMA TF (tilt-free dual bound) -- PROVED (proof below; numerical check pending)
Statement. Setting of Prop 3.112, |B| = 10, any realization with r = 2, n_t = 7 - m. V := span(phat_k: k > n_t) (+) R_1 (contains
L, B_1, C_1). W_C = sign(Theta_AC) on U_1 (+) L, W_LL = P_L W_C P_L, W_B = sign(Theta_BC) on B_1, Lam^V = P_L P_B1 + P_B1 P_L.
For every mu > 0:
  D_AC + D_BC <= F_0 - (3/4) mu eps + (sqrt3/2) sqrt(eps * tr(P_L - W_LL^2)) <= F_0 + tr(P_L - W_LL^2)/(4 mu),
  F_0 := tr(W_LL + W_B - mu Lam^V)_+ - mu/4 - tr(W_LL)/4 - tr(W_B)/4   (operators on V).
F_0 with W_LL a sign operator is EXACTLY the dual (*) of Lemma 3.98 for the 2-dim pair (L, B_1) in V. So the tilted problem is the
untilted dual with W_A relaxed to the contraction W_LL and the eps-FREE penalty tr(P_L - W_LL^2)/(4mu).
Proof: Prop 3.112(h); pinching of M = W_LL + W_B - mu Lam^V w.r.t. V = span(phat) (+) R_1: tr(P_R1 M P_R1)_+ + tr(P_phat M P_phat)_+
<= tr M_+, with P_R1 M P_R1 = J W_LL J^* + W_B - mu Lam_1 and P_phat M P_phat = Gamma W_LL Gamma^* (W_B, P_B1 live in R_1 perp phat);
-tr(Z)_+ + (3/4)tr Z <= 0 for Z = Gamma W_LL Gamma^*; ||Gamma(1-W^2)^(1/2)||_1 <= ||Gamma||_2 ||(1-W^2)^(1/2)||_2 = sqrt(eps tr(1-W^2));
max_t [(sqrt3/2) a t - (3/4) mu t^2] = a^2/(4 mu).
Numerics (explore_unif.py, explore_unif2.py; guidance): with the crude AB loss lambda*(theta + 3eps/4 + (sqrt3/2)sqrt(m eps))
and mu > lambda, random configs: W_LL with eigenvalue +1 (inertia (2,1), m = 1): all 60 certified (worst -0.0375);
W_LL with eigenvalue -1: worst +0.0925 (k = (0.262, 0.298), both cosines < 1/2) -> needs the sharper AB bound (H*_B <= 0 case).

## CONTINUATION after external pause
RESUMED: 2026-12-26 06:37:33 UTC. Working time before the pause: 19:34:25 -> 19:54:30 (file times; the entry labels "19:58" and
"20:24" above were mis-estimated, the true times are about 19:44 and 19:54) = 20 min. Remaining 80 min.
NEW DEADLINE: 2026-12-26 07:57:30 UTC.
### entry 3 (06:50 UTC) checks of LEMMA TF; AB bound PHI**; numerical feasibility of an eps-free 5-parameter certificate
* check_tf.py (check_tf.log): 24 complex synthetic tilted models (m = 1, 2; dim C_1 = 2,3,4; eps up to 0.21), TRUE sign operators,
  mu in {0.05..100}: (h) of 3.112, the pinching inequality (min slack -1.2e-15 = rounding), TF1, TF2 >= TF1, PHI_AB, R2G-AB: never
  violated. For m = 1 both inertias of W_C occur ((1,2): 9 models, (2,1): 3); for m = 2 always inertia (2,2).
* AB bound PHI** (PROVED, proof in final report): D_AB <= max_{w1>=w2 in [-1,1]} [w1(h1+3eps/4) + w2 h2 + (sqrt3/2)sqrt(eps c(w))],
  c = min(2-w1^2-w2^2, m max_i(1-w_i^2)); for m = 1 closed form PHI**_1 = max(|h1+3eps/4| + sqrt(h2^2+3eps/4), |h2| + sqrt((h1+3eps/4)^2+3eps/4)).
* Feasibility (adversarial NM searches, guidance): certificate "lam*PHI** + C-part - (3/4)mu eps < (7/12)(2+lam) for all eps <= emax":
  explicit omega (explore_cert2): m=1 s=+1: -0.0845, s=-1: -0.0406, m=2: -0.0345 (all certified);
  5-param version with omega eliminated by convexity (explore_v3/v3b): m=1 s=+1 (2-point chord, RG-OMEGA): -0.0559;
  m=1 s=-1 2-point: +0.0037 (fails), 3-point piecewise chord: -0.0353; m=2 bilinear 4-corner: +0.0821 (fails).
  Crude a2 := m with sign types only (explore_cert5): fails for m = 2 and s = -1.
  => plan: interval B&B for m = 1 (n_t = 6), both s, 3-point piecewise chord, 5 box parameters (round-6 parametrisation).
### entry 4 (07:00 UTC) interval B&B r2_bb.cpp for m = 1 (n_t = 6)
* r2_bb.cpp (derived from round-6 ref_bb_iv.cpp: same interval arithmetic, frame, interval LDL*). 5 box parameters
  (b8, b9, t, phi, t'); per box three certified F_0 values (w = 1, 0, -1: W_LL = s ee* + w(P_L - ee*)), 3-point chord in omega,
  PHI1 for D_AB, eps in [0, emax] by 600 sub-intervals with monotone bounds, (lam, mu) chosen in floating point.
* W_B = P_B runs: s=+1: PROVED, 2018 boxes (752 certified, 186 eps-infeasible, 116 symmetry, 155 D_AB <= 7/12), 0.2 s;
  s=-1: PROVED, 3140 boxes (1362 certified, 118, 132, 158), 0.3 s. Soundness sampler (exact F_0 at random points of certified
  boxes vs certified Fbar): 9024 + 16344 samples, 0 violations (max F_0 - Fbar = -0.037).
* check_bbred.py (18 synthetic m = 1 models, both s, all W_B types): PHI1 - D_AB >= 1.4e-8; emax slack >= 0.095; Lemma TF
  (m = 1) slack >= 0.25; chord - TF >= 4.4e-8; canonical-frame F_0 (parameters read off the model and brought into the box
  domain) = model F_0 to 7.1e-15.  C++ F0point = Python transcription to 4e-15 (12 random points).
* W_B = reflection runs (s = +1, -1) launched 06:56 (time limit 1600 s each).
### entry 5 (07:15 UTC) runs; m = 2 guidance
* r2_bb.cpp v2 (adaptive eps pieces 64 x 16, PHI pre-check 100 pieces; same decisions as v1 on the P_B runs), W_B reflection
  runs split by initial-box parity into 2 parts per s. s=+1 part 0: PROVED, 3,395,632 boxes, 285.7 s, sampler 0 violations.
  Others running; helper r2_bb_rev.cpp (identical certificate, reverse order of initial boxes) started for s=-1 part 1.
* m = 2, omega-elimination by a 3x3 grid in (w1, w2) (separate convexity -> piecewise bilinear upper bound; explore_v3m2.py):
  adversarial max -0.0118 (5 starts, seed 3) and -0.0278 (6 starts, seed 11): feasible but thin; 4 corners: +0.082.
### entry 6 (07:21 UTC)
* s=+1, W_B reflection: part 1 PROVED (8,063,474 boxes, 677.6 s). So s = +1 is complete (P_B and reflection).
* check_pert.py (check_pert.log): 20000 random (centre, box, point) triples: ||W(x) - W(c)||_1/2 / err_bound <= 0.9945
  (P_L, P_B: nearly tight, as expected), 0.826 (w = 0), 0.785 (w = -s), 0.874 (reflection W_B). No violation.

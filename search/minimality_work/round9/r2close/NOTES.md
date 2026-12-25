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

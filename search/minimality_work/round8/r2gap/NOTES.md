# round8 / r2gap  NOTES

START: 2026-12-25 12:03:41 UTC
DEADLINE (90 min working time): 2026-12-25 13:33:41 UTC

Direction r2gap: close the rank-two window (r=2, n_t in {5,6}, degrees <= 3), then rank three.

## Log
- 12:03 started; reading CONTEXT2..8, exclusions/13, round7/rank56.

### entry 1 (12:30 UTC) reading done; reformulations (PROVED, elementary; to be checked numerically)
Read CONTEXT2-8, exclusions/13 (3.89-3.99), round7/rank56/NOTES.md, verify-rank56/VERDICTS.md, ref_bb_iv.cpp.
Setting of R56-STR (m = 1, 2): R = N (+) R1, A_R = U_1 (+) L, B_R = span(b_k) (+) B1, C_R = span(c_k) (+) C1, Gamma, J, eps.
F1 (B/C symmetry). P_L Pi_B P_L = P_L Qh_B P_L and P_L Pi_C P_L = P_L Qh_C P_L with Qh_Y = (3/4) sum_k phat_k phat_k^* + P_Y1
   (positive contractions on span(phat) (+) R1); so the LL blocks of Theta^A_B and Theta^A_C have the SAME form
   (3/4)Gamma^*Gamma + J^* P_Y1 J - 1/4 and the off-diagonal blocks are +-X (sign irrelevant): B and C enter symmetrically.
F2 (B-side form, linear in P_L). On B_R = span(b_k) (+) B1: Theta^B_A = P_{B_R} P_L P_{B_R} - P_B1/4
   = [[(3/4) Gamma Gamma^*, Y_B^*],[Y_B, P_B1 N P_B1 - 1/4]], N = J J^* (on R1), Y_B = (sqrt3/2) P_B1 J Gamma^*;
   ||Y_B||_HS^2 = tr(P_B1 (N - N^2)).  Same for C (with -sqrt3/2).  tr|Theta^B_A| = D_AB (equal dims 2+m);
   tr|Theta^C_A| = D_AC + (k-2)/4, k = dim C1.
F3 (omega-elimination, m = 1). A 3x3 Hermitian unitary W compressed to the 2-dim L has eigenvalues {+-1, omega}; for
   convex f on [-1,1] and c >= 0: max_omega f(omega) + c sqrt(1-omega^2) <= (f(1)+f(-1))/2 + sqrt(((f(1)-f(-1))/2)^2 + c^2).
Parameter count for a B&B on R56-DUAL after F1-F3: 8 continuous parameters for m = 1 (k8,k9, eps, gamma-direction, e(2), W_B(2)),
   about 11 for m = 2.  Not feasible in this session as a plain bisection (round 6 needed 1e7 boxes for 5 parameters).

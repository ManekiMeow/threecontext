# VERDICTS: referee of round7/eight3 (H8 direction)

Start: Fri Dec 25 07:11:27 UTC 2026. Deadline: 08:01:27 UTC (50 minutes).

Claims to verify: E8-SIGN, PRIOR-R, PRIOR-C8F, E8-MIN, E8-SPERNER, E8-ISO, E8-DEG, E8-FK, E8-MATCH, E8-IRR, E8-NU
(numerical/conjecture items E8-NM, E8-FROZEN, E8-RMAP, C8-PAIR-OPEN are guidance only; checked only for honesty of labelling).

## Verdicts (appended as reached)

### Hand re-derivations (07:23 UTC); numerical checks follow below

Read: CONTEXT2-7, exclusions/13 (Lemma 3.68, 3.74, 3.75, 3.76, 3.82, 3.86, Cor 3.56), 01 (Theorem 3.1, stability
remark), 03 (Cor 3.2), round6 connect8 NOTES (C8-KAPPA, C8-FIFTY) and verify-connect8 VERDICTS (both verified;
C8-KAPPA with the "iff d = 20" clause dropped, only the inequality is used here).

- E8-NU: CORRECT. C8-KAPPA (verified inequality): chi_X'^2 = 4 nu_X tau_X'^2 <= 4 nu_X(1-nu_X-nu_X')/(1-nu_X'), so
  omega_X' <= g(t) = t + 4nu(1-nu-t)/(1-t), t = nu_X' in (0, 1-nu] (nu_Y+nu_Z <= 1, Lemma 3.74(d)). g'(t) = 1 - 4nu^2/(1-t)^2
  (re-derived), <= 0 on [0,1-nu] when nu >= 1/2, so omega_X' <= g(0) = 4nu(1-nu); C8-FIFTY (verified, "every 11-event
  context" of H8) gives 4nu(1-nu) > 1/50, i.e. nu < (1+sqrt(0.98))/2 = 0.9949747. Trivial for nu < 1/2.
- E8-ISO: CORRECT. Pi_X g_a = <g_x|g_a> g_x, Pi_A g_x = <g_a|g_x> g_a; pairing with psi gives s_a = <g_x|g_a>s_x,
  s_x = <g_a|g_x>s_a, so |<g_a|g_x>| = 1 (s_a s_x > 0); g_a in S_A cap S_X and not parallel to psi (c_a <= 1/9 < 1).
  (Alternative: Prop 3.82(a), the component {a,x} has positive probability.)
- E8-MIN: CORRECT. Re-derived: (3P) = y_a^*Xi_{N(a)}y_a' - y_a^*Xi_{C}y_a' = y_a^*(diag(1/3,nu) - diag(1/12,nu-1/4))y_a'
  uses (R) for a and Hermiticity of Xi; (O) = frame - (R)(a) - (R)(a') + (T2) gives diag(1 - 2/3 + 1/12, omega - 2nu
  + nu - 1/4) = diag(5/12, chi^2 - 1/4); (NN^*)_{aa'} = (T2) + (O) - (SA) = y^* diag(0, omega-1) y'; diagonal from the
  frame: 9c_a + omega u_a = 1 - (1-omega)u_a. Global column sum: sum_x c_x n_x = sum_a m_N(a), sum_x c_x U_x =
  sum_a u_a m_N(a), and (R) in the form 9c_a m_N = 3c_a + (Q_N - nu)u_a turn the left side into omega - nu = chi^2,
  while the right side is chi sum_x phi_x conj(b_x) = chi <2Pi_X h|xh_2> = chi^2. Tautology confirmed.
- PRIOR-C8F: CORRECT. |phi_x| = 2|<l|E g_x>| <= 2||E g_x|| = sqrt(1-9c_x) (Lemma 1.1, any event, any unit l).
  Side remark "automatic at the pair level when omega <= 1" also CORRECT, and here is why (the agent did not say):
  |N| = |M| entrywise (needs G o K = 0) gives (M^*M)_xx = (N^*N)_xx, i.e. 9c_x + |phi_x|^2 = 1 - |a_x|^2 - |b_x|^2 +
  |phi'_x|^2, so the pair system itself implies u_x := 1-9c_x = |a|^2+|b|^2+4sqrt(nu)chi Re(conj(a)b) (the u-formula of
  Prop 3.86(a)); then u_x - |phi_x|^2 = (a,b)^*[[1-nu, sqrt(nu)chi],[sqrt(nu)chi, 1-chi^2]](a,b) >= 0 (det 1-omega).

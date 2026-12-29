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

### Numerical runs (07:17-07:22 UTC)
- Agent scripts rerun: check_sign.py seed 8 (40 realizations, 80 pairs; all identity errors <= 2.5e-14, same as logged),
  check_synth.py (18 models, operator identities <= 1.2e-14, min sv G_YZ 4.1e-3), check_yz.py (formula 9.5e-16, sv 4,5 ~2e-15,
  sv 3 = 0.59), nm_twoa.py / nm_inspect.py (numbers of E8-NM reproduced: C8-F excess 2.40e-2, (R) first components
  1.0642/1.0639/1.0107, c_a = 0.0867 at n_a = 2, no nested pair, two support components).
- OWN ref_synth8.py: own eight-plane subspace models (own tail construction from Theorem 3.76(b)(3); r = dim R = 3, 4, 5;
  60 models, complex and real, random nu_Y + nu_Z < 1, random unitary event bases). G = U_A^*DU_X (6e-17) and 2K = U_A^*D'U_X
  (8.9e-16) with the stated D, D'; phi = sqrt(nu)a + chi b; G + 2K = M; NN^* (2.1e-15); N^*N = I - P_XR + conj(phi')phi'^T
  (2.1e-15); spectra (4.3e-15); offdiagonal G(2K)^* = y^*y'/4, GG^* = y^*diag(1/12,nu-1/4)y', 2K(2K)^* = y^*diag(5/12,chi^2-1/4)y'
  (<= 2e-15); full-sum (R), (C), frames; Pi_A 2Pi_X h = nu l; rank G_AX = 10 with G_AX conj(b) = 0; G_YZ invertible
  (min sv 5.2e-3 over 60 models); YZRANK formula (8.9e-16), 4th sv of G_YZ + 2K^YZ <= 9e-16; tail block entry 11 = 0, det =
  -tau_Y tau_Z. (First run had a phase bug in MY tail construction (tau not real positive); fixed, then all pass.)
- OWN ref_genuine8.py: own identity code on rlz.py realizations (base + extra + split + 3 degenerate; 24 realizations, 16
  eight-plane (A,X) pairs, chi = 0) and on 26 round-6 twisted splits (52 pairs, chi != 0, complex): G o K = 0, G + 2K = M,
  N = eps o M, NN^*, N^*N with P_XR computed as Pi_X - P - P_{Pi_X U} (general |X|), spectra, u-formula from |N| = |M|,
  C8-F (X- and A-events), (R) on N(a) (680), F_N and DEG scalar forms, (3P)/(SA)/(T2)/(O) (6120 ordered pairs each), (C) on
  N(x) (995), column identity and reality of its right side, G_AX conj(b) = 0, YZRANK formula (general sizes), FK(b)-type
  bound |N_A(x)| + |N_X'(x)| <= |X'| (749 events): all <= 2.2e-14 or with the right sign. 124 nested pairs: all have
  y_a^*y_a' = 0, u_a + u_a' = 1 and exactly 8 rigid events in A (consistent with E8-SPERNER: its hypothesis "<= 2 rigid"
  fails there). 544 rigid instances: m_N = 1/3, |N| >= 4. NOT exercised by any genuine realization: |N_X(a)| <= 3,
  n_x >= 4 with U_x < 1 (the same limits the agent reported).
- OWN ref_ineq8.py (stress tests of the steps whose hypotheses never occur in realizations): TWO-A on 2e6 samples with
  c_x < 1/9, |phi_x|^2 <= 1-9c_x (half on the boundary): min |r_a|^2 = 3.000017 >= 3; the bound is SHARP (symmetric family
  c_x = 1/12, aligned phi on the C8-F boundary gives |r|^2 = 3, c_a = 1/12). E8-NU: g(t) - g(0) <= 0 on a grid of
  nu in [1/2,1), and 4nu(1-nu) = 1/50 at nu = (1+sqrt .98)/2. IRR: 2.5e5 admissible random data satisfying the column
  identity: all three inequalities hold.

### Verdicts on the proved claims (07:24 UTC)
- E8-SIGN: CORRECT. Re-derived: Pi_X maps u_j to -(1/2)w_j and Pi_X' gives (-1/2)(-1/2) = 1/4 on the trine planes (phases
  with all three overlaps -1/2 exist: (1,0), (-1/2,-sqrt3/2), (-1/2,sqrt3/2)); on R, <l|xh_1> = sqrt(nu), <l|Pi_X'|xh_1> =
  sqrt(nu')<xh'_1|xh_1> = 0, <l|Pi_X'|xh_2> = sqrt(nu')tau_X, so 2K tail = chi = 2sqrt(nu_X')tau_X (= Prop 3.86's chi).
  D - D' = diag(-1, -I_8, [sqrt nu, -chi]) gives NN^* and N^*N; DD'^* = diag(2, -I/4, 0), DD^* = diag(1, I/4, nu),
  D'D'^* = diag(4, I/4, chi^2) with <g_a|P_U|g_a'> = -ss' - conj(lam)lam' give (3P), (T2), (O); triangle-freeness
  (G o K = 0) localizes the sums. (R): cleanest citation is Prop 3.75(a) (Pi_A v_2 = nu_X l + kappa_X, kappa_X = 0);
  the agent's route via Lemma 3.74(d)/Theorem 3.76(b)(2) is also valid. (C) and both frames re-derived
  (sum_x s_x conj(phi_x) = 2<psi|E l> = 0). All forms verified numerically (own code, synthetic and genuine).
- PRIOR-R: CORRECT. Second component of (R) gives F_N = -(Q_N - nu)r_a/3; inserting into the first gives the real
  identity 3m_N - (Q_N - nu)|r_a|^2/3 = 1; the pair (F_N, m_N) is equivalent to (R) (the imaginary part of the first
  component vanishes automatically). Column form re-derived from (C) with 9f_A(x) = n_x - U_x and sqrt(nu)a_x = phi_x - chi b_x;
  it is Prop 3.86(d) (B_y Phi_y = phi_y conj(b_y) since B_y = e^{i theta}conj(b_y) is real).
- E8-SPERNER: CORRECT. (a) nested => empty (3P) sum => 9s_a s_a' = |lam_a||lam_a'| => (1-u_a)(1-u_a') = u_a u_a' =>
  u_a + u_a' = 1 = sum_A u => 8 rigid events, against Theorem 3.1 (three rigid events force 12 events in Y, Z). (b) empty
  N_X(a) gives s_a = sum_x G_ax s_x = 0; N_X(a) = {x} gives N_A(x) = {a} by (a), then E8-ISO, against Cor 3.56(4).
- E8-DEG: CORRECT. Identity = PRIOR-R with |r_a|^2 = u_a/c_a. (i) u_a = 0 => m_N = 1/3, and c_x < 1/9 on Y, Z (Cor 3.2)
  => |N| >= 4. (ii) |N| = 3 => m_N < 1/3 => (Q_N - nu)u_a < 0. (iii) per-term bound 3c_x + |r_a|sqrt(c_x(1-9c_x)) =
  (1 - cos t + |r| sin t)/6 <= (1 + sqrt(1+|r|^2))/6 re-derived; two terms => |r|^2 >= 3 => c_a <= 1/12 (sharp, see stress
  test). Four events with u >= 1/4 would leave six rigid events. Count: each a has |N_X(a)| >= 3 except at most 3 events
  (each possibly for both X), so the sum is >= 60 - 6 = 54. Correct as stated.
- E8-FK: CORRECT. (a) Pi_Y restricted to S_Z is block diagonal over the mutually orthogonal reducing pieces C psi, T_j, R:
  1, -1/2, and [[0, tau_Z],[tau_Y, rho]] with det -tau_Y tau_Z != 0 (Theorem 3.76(b)(3)); so G_YZ is invertible (synthetic
  check above). Rows cap_T N_Y(a) vanish on columns cup_T N_Z(a) (triangle a-y-z); Frobenius-Koenig. (b) G_AX' rank 10
  (Prop 3.86(c) for X') => its 10 rows are independent; rows N_A(x) vanish on N_X'(x) => p + q <= 11. Hall surplus: if
  |N_X(T)| <= |T| the 11 - |N_X(T)| > 10 - |T| columns outside N_X(T) live in C^{A minus T}, a kernel vector supported
  there is a multiple of conj(b) (Prop 3.86(c)), so b = 0 on N_X(T).
- E8-MATCH (incl. E8-YZRANK): CORRECT. Leibniz term of det G_YZ != 0; Y-Z edges have no common A-neighbour; K^YZ = 0 on
  edges. Rank formula: psi gives 1 + 2 = 3, trine planes <v|(1 + 2uu^*)|w> = -1/2 + 2(1/4) = 0, tail form between the
  2-dimensional Y_R and Z_R: rank <= 1 + 2 = 3 (verified: synthetic and genuine).
- E8-IRR: CORRECT. n >= 4 => n-3-U >= 1-U > 0 (U < 1 assumed; automatic for n <= 7 since A has >= 8 non-rigid events);
  phi != 0 (else c(n-3-U) = 0); (1-U)|phi|^2 < chi|phi||b|; c(n-3-U) <= max_p [chi|b|p - (1-U)p^2] = chi^2|b|^2/(4(1-U));
  terms with U = 1 vanish, sum_x |b_x|^2 = 1. Corollaries with eta follow. (Not exercised by realizations; random
  admissible data confirm.)

### Citation check (07:27 UTC)
Theorem 3.76(b)(1)-(4), Prop 3.86(a)-(d), Prop 3.75(a),(b),(g), Lemma 3.74(c),(d), Lemma 3.68 (T2)/step 3, Theorem 3.1
(three rigid events => >= 12 events elsewhere), Cor 3.2 (only the 10-event context of (10,11,11) can hold rigid events),
Cor 3.56(4), Lemma 1.1, Prop 3.82(a), C8-KAPPA (inequality part), C8-FIFTY: all exist and say what is used. The
stability remark after Theorem 3.1 (01-basic-bounds.md, non-explicit eps) cited in next ideas exists. "C8-SPARSE"
(cited in C8-PAIR-OPEN) exists in round6/connect8 NOTES (superseded by C8-RAYS); harmless.

### Guidance / conjecture items (not proved claims; checked for honest labelling)
- E8-NM (numerical): numbers reproduced with nm_twoa.py / nm_inspect.py (nu = 1, kappa^2 = 0, C8-F excess 2.40e-2,
  (R) first components 1.0642 / 1.0639 / 1.0107, three n_a = 2 events with c_a = 0.0867 > 1/12, two support components,
  no nested pair). Negative s entries in the stored point are a sign gauge (real case), r_a and f_x are invariant.
  Labelled as guidance: fine.
- E8-FROZEN (numerical): fixsup.py rerun (in scratchpad): start 2.866e-3, end 2.583e-3 after 43 iterations, nu stays 1:
  reproduced. Unknown count 45 + 55 + 2 - 28 = 74 and 110 equations re-counted (O(8) acts on the trine block of both bases,
  D and D' are scalar there). The agent's own caveat (count is not evidence) is right.
- E8-RMAP (numerical): two points rerun with other seeds, 20 s each: nu = .95 -> 1.469e-4 at chi^2 .0443, nu = .5 ->
  6.666e-4 at chi^2 .5000, identical to resid_map.log. Others not rerun. Guidance only.
- C8-PAIR-OPEN (conjecture): correctly labelled open; the list of necessary conditions consists of verified items.

### Extra rerun (07:27 UTC)
check_sign.py seeds 3, 5, 13, 17 rerun: all logged numbers reproduce (e.g. seed 13 C8-F max -8.11e-2 over 780; seed 17 DEG
1.40e-14 over 800, 640 rigid instances; nested pairs 132/130/132/134, all with u_a + u_a' = 1).

## SUMMARY TABLE (written 07:28 UTC, before the 08:01 deadline; all checks done)
| claim | claimed status | verdict | note |
|---|---|---|---|
| E8-SIGN | proved | correct | D, D' re-derived; all matrix forms verified on own synthetic models (60, d = 20..22) and own genuine checks (68 pairs, chi != 0 in 52) |
| PRIOR-R | proved | correct | scalar forms equivalent to (R); column form = Prop 3.86(d) |
| PRIOR-C8F | proved | correct | Cauchy-Schwarz + Lemma 1.1; pair-level remark correct because |N| = |M| implies the u-formula (justification supplied) |
| E8-MIN | proved | correct | (3P), (O), NN^* re-derived from (R) + (T2) + frames; global column sum is a tautology |
| E8-SPERNER | proved | correct | nested => u_a + u_a' = 1 => 8 rigid (Theorem 3.1); 124 + 528 genuine nested pairs all have 8 rigid events |
| E8-ISO | proved | correct | elementary |
| E8-DEG (incl. TWO-A) | proved | correct | TWO-A bound sharp (c_x = 1/12, aligned phi); count >= 54 correct |
| E8-FK | proved | correct | Pi_Y: S_Z -> S_Y block-diagonal invertible (det -tau_Y tau_Z); Frobenius-Koenig; Hall surplus via ker = C conj(b) |
| E8-MATCH (+YZRANK) | proved | correct | Leibniz term; rank-3 formula verified (synthetic and genuine) |
| E8-IRR | proved | correct | algebra from the column identity; hypotheses never met in realizations, random admissible data confirm |
| E8-NU | proved | correct | from C8-KAPPA (inequality) and C8-FIFTY; monotonicity and root re-checked |
| E8-NM | numerical | correct as guidance | numbers reproduced |
| E8-FROZEN | numerical | correct as guidance | rerun reproduces 2.866e-3 -> 2.583e-3, nu = 1 |
| E8-RMAP | numerical | correct as guidance | 2 of 7 points rerun with new seeds, identical minima |
| C8-PAIR-OPEN | conjecture | open (honestly labelled) | no proof claimed |

No counterexample found. No proved claim needs a fix. Scope note for users of these results: E8-SPERNER, E8-DEG(i)-(iii),
E8-IRR and E8-FK(a) are H8 statements (they use Theorem 3.1 / Cor 3.2 / Theorem 3.76(b)(1),(3)), not pair-system
statements; their hypotheses (<= 2 rigid A-events, |X| = 11, tau's > 0) never hold in the known realizations, so only
their algebra could be tested (done above).
Files: ref_synth8.py, ref_genuine8.py, ref_ineq8.py (this folder).

Returned via StructuredOutput at 07:25 UTC (before the 08:01 deadline).

# Verdicts for direction aligned2 (round 5)

Start: 2026-12-24 16:18:17 UTC. Deadline: 17:08 UTC (50 minutes).

## Interim (16:23 UTC)
Read CONTEXT2-5, exclusions/13 (Thm 3.53), round4/aligned/NOTES.md entries 1-9, round4/verify-aligned/VERDICTS.md
(R3-AL-CALC, AL-SPERNER-YZ, R3-AL3, R3-U3, AL-FORMS verdicts), round5/aligned2/NOTES.md.  First hand pass over all 12
claims: no failing step found so far.  Now rerunning the agent's scripts and writing independent checks (vcheck.py).

## Scripts and reruns (16:25 UTC)
* Agent scripts rerun: count_mix.py, count_mix2.py, check_m7.py, check_pair.py give output byte-identical to the stored
  logs; check_mix.py reruns with the same numbers (worst 3.4e-16 synthetic, <= 1e-14 mixed).
* vcheck.py / vcheck.log (my own code, written from scratch):
  (1) AL2-DICH: all six bilinear formulas, the eta/K/K'/K^{-1} forms, alpha unitary, beta and gamma Parseval,
      R_Z v_j = -u_j and Phi = alpha^* omega, on 40 synthetic aligned models (complex, random phases in the blocks, sector
      shapes (0,0),(0,2),(2,0),(1,1),(2,1),(1,2), sectors NOT orthogonal to each other): worst 1.5e-15.
  (2) Mixed flat models (s = 1/sqrt10, random P1 perp s): closed forms of M_Z, M_Y, X, M_Z^{-1} = P + 3P1 + 6P2,
      K^{-2} = P + 9P1 + (9/4)P2, I + 4K' = 5P - 3P1, 2I + 3K = 5P + P1, (5P - 3P1)K = 5P + P1: worst 1.2e-14.
      Directions: min phi_C(4-sets) - 1 = +1.3e-7, max phi_C'(2-sets) - 1 = -1.3e-6, min phi_C'(5-sets) - 1 = +3.2e-7
      (correct signs).  Forced models (P1 1_N = 0 for two 4-sets with k = 0..4): phi = 1, C_N^{-1}s_N = (5/2)s_N,
      K eta = 0 on N, <psi|eta> = s_z, zeta-Gram (5/8)ss'(6k-8): 2.2e-15.  Y-side forced models (size 2 with P1 1_N = 0,
      size 5 with P2 1_N = 0): phi' = 1, C'_N^{-1}s_N = 5s_N resp. 2s_N, (P - C')eta = 0 on N, omega-Gram formulas:
      1.3e-15; <(I-P)1_N5|1_N2> = -1 for disjoint 2-/5-sets.
  (3) Exact (Fractions): U(m) = 1,3,4,4,5,4,4,2; m = 7 projectors P1 = I - P_V (k = 0,1,2): off-diagonal values
      {-1/2,-1/4,0} (only the rest pair at -1/2), {-5/18,..,1/6}, {-5/14,..,1/7}, and 32, 33, 34 pairs needing size-3
      cover (> 30); independent (11,11) scan: m = 1, 2 no survivors, m = 7 survivors with n4 = 3 only (3,0), m = 8 only
      n4 >= 4; Y-side maximum 153/20 at (n2,n3,n4,n5) = (0,0,9,1); packing brute force: max family of 4-subsets of [10]
      pairwise meeting in <= 1 point is 5, all 720 five-families through a fixed set have r_p = 2 and no 4-set meets all
      five in >= 2 points; MASS pair inequality on a grid (W = 1,2,4,5,8, p in [W^2/64, 1.5]): sup g - 16/(8+|W|) <= 2e-16;
      psi-bound tightness for (5,0), m = 3: c = 4/45, X3 = 5/9, 20/81 = 20/81.
* vgenuine.py / vgenuine.log: the general (non-aligned) facts used inside the proofs -- <x|Pi_W|y> = 0 on X-Y edges,
  G_XY = 0 on N_X(w) x N_Y(w), sum_{x in N_X(w)} s_x <x|w> = s_w, Phi = [<x|R_W|y>] a contraction with Phi s_Y = s_X --
  on all 21 rlz.py realizations (H33, blow-ups, certified (10,11,29), (11,11,16), (11,11,14), complex, degenerate and
  split ones), all six ordered pairs: worst 4.1e-15.  (No aligned nine-block realization exists, so the aligned-specific
  identities can only be tested on synthetic subspace models; the zero patterns rest on the proofs, re-derived below.)

## Verdicts (each re-derived by hand, 16:26-16:40 UTC)

### AL2-DICH -- CORRECT
Re-derived from the block maps of R3-AL-CALC (verified round 4): on T_j, Pi_A, Pi_Y, Pi_Z are the projections onto
u_j, v_j, m_j with <u|v> = kappa, <u|m> = lambda = sqrt((1-kappa)/2), <v|m> = -lambda (m = (u-v)/sqrt(2(1-kappa)));
on R, Pi_A = 0, Pi_Y = P_Ysec, Pi_Z = P_Z''.  Pi_Z g_y = s_y psi - sum lambda b_j m_j + P_Z'' r_y gives
s_a s_y - sum lambda^2 conj(a_j) b_j; Pi_Y g_z = s_z psi - sum lambda c_j v_j + P_Ysec q_z gives s_a s_z - sum kappa lambda
conj(a_j)c_j; Pi_A g_z = s_z psi + sum lambda c_j u_j gives s_y s_z + sum kappa lambda conj(b_j) c_j; plain products
likewise (only sector term <r_y|q_z>).  Edge => no common neighbour in the third context (triangle-free) =>
<a|Pi_Z|y> = sum_z <a|z><z|y> = 0 etc.  eta_z = (s_z, lambda c_j), K eta_z = (s_z, -kappa lambda c_j),
eta_y = (s_y, kappa b_j), K' eta_y = (s_y, -(1-kappa) b_j/2), K^{-1} = P - sum u u^*/kappa: all as stated.  The structured
statement already carries the wording fix (only the direction "every Z-event's eta_z has disjoint supports" is
claimed).  Numerics: vcheck (1), 1.5e-15.

### AL2-ZB -- CORRECT (precision note)
alpha unitary; beta, gamma Parseval (compressions of Pi_Y, Pi_Z to C psi + span v_j, resp. m_j, are the identity).
Zero block S x T of G_AY: alpha_S^* diag(1,kappa) beta_T = 0, so rank beta_T <= 10 - |S|; ker beta_T embeds in ker beta
(dim |Y| - 10), so rank beta_T >= |T| - |Y| + 10; hence |S| + |T| <= |Y|.  N_A(z) x N_Y(z) is a zero block by
triangle-freeness.  A-Z the same with diag(1,lambda) and gamma.  Y-Z: beta_T^* diag(1,-lambda) gamma_U = -R_T^* Q_U, of
rank <= min(dim Ysec, dim Z''); Sylvester (inner dimension 10) gives rank beta_T + rank gamma_U <= 10 + r.
Precision note: the general bound is |N_Y(a)| + |N_Z(a)| <= |Y| + |Z| - 10 + min(dim Ysec, dim Z''); "= 12" in the
statement presumes |Y| + |Z| = 22 (the maximal cases (10,12), (12,10)); for smaller sizes the bound is smaller, so
"<= 12" stays true in every open case.  Not decisive alone (as the agent says).

### AL2-MIX -- CORRECT
q_j = 1/9 for both values and sum (kappa - 1/2)^2 = 9/36 = 1/4 for every m (so the profile is compatible with
alignment; m = 0, 9 are the isoclinic cases already excluded).  (L): 2c = (2/9) sum|x_j|^2 gives c_a = 1/10 and, for Y/Z
events, 10c = 1 - ||sector||^2.  C = (2/3)(I-P) - P1/3; M_Z = (I+P-C)/2 = (5/6)P + I/6 + P1/6 (eigenvalues 1, 1/3, 1/6);
M_Y = P + C^2 = (5/9)P + (4/9)I - P1/3; X = P - Q = (10/9)P - I/9.  (M-a) from R3-AL3 with kappa_- = 1/3, kappa_+ = 2/3:
f_Z in [1/4, 2/5] -> |N| in {3,4}; C' eigenvalues 1 and 1/4 -> f_Y in [1/5, 1/2] -> |N| in {2..5}.  (M-b): 0 < C_N <=
B_N = (2/3)(I_N - s s^*) (B_N > 0 as f < 1), operator monotonicity of inversion, Sherman-Morrison s^*(I-ss^*)^{-1}s =
f/(1-f): 1 = phi(N) >= (3/2)(2/5)/(3/5) = 1, equality plus PSD difference gives C_N^{-1}s_N = (5/2)s_N; then
<s_N|C|s_N> = (2/5)f = 4/25 = (2/3)(f - f^2) and (2/3)(I-P) - C = P1/3 >= 0 forces P1 s_N = 0.  (M-c): (M_Z)_ab =
1/12 + (P1)_ab/6 = 0 (P1 may be complex Hermitian; the value is forced real); budget ||P1||_F^2 - sum (P1)_aa^2 <=
m - m^2/10, each uncovered unordered pair contributes 2*(1/4); P2 version with (P2)_ab = 2/5, rank 9 - m; U(m) recomputed
exactly.  (M-d): M_Z^{-1} = P + 3P1 + 6P2, P2 1_N = (I-P)1_N, 1_N^* P 1_N' = 16/10: 16/10 + 6(k - 16/10) = 6k - 8, times
(25/4)(1/10) s s'.  Numerics vcheck (2), (3a).

### AL2-MIX-Z10 -- CORRECT
|Z| = 10 => Z'' = 0, the zeta_z are an ONB, neighbourhoods distinct (AL-SPERNER-YZ (S2); even without distinctness,
equal neighbourhoods would give parallel zetas).  6k = 8 impossible => at most one size-4 Z-event; coverage <= 6 + 9*3 = 33,
so >= 12 Z-uncovered pairs > U(m) <= 5.  Hence the mixed profile with |Z| = 10 (case (12,10)) is excluded, any d.

### AL2-MIX-Y -- CORRECT
C' = P1 + P2/4.  Size 2: C'_N >= (1/4)(I_N - ss^*) => phi' <= 4f/(1-f) = 1, equality => C'_N^{-1}s_N = 5s_N,
<s|C'|s> = 1/25 = (1/4)(f - f^2), C' - (I-P)/4 = (3/4)P1 => P1 s_N = 0.  Size 5: C'_N <= I_N - ss^* => phi' >= 1, equality
=> C'_N^{-1}s_N = 2s_N, (I-P) - C' = (3/4)P2 => P2 s_N = 0.  K^{-2} = P + 9P1 + (9/4)P2; Gram values recomputed:
(5/2)ss'((9/4)k - 1/2), (2/5)ss'(9k - 20), ss' (the mixed term: 1_N^*P1 1_N' = 1_N^*P2 1_N' = 0, 1_N^*P1_N' = 1);
none vanishes for integer k.  |Y| = 10: omega ONB => at most one event of size 2 or 5.  b^1 = 0 => K'eta_y =
(5/4)s_y psi - eta_y/4 vanishing on N => eta_y = 5 s_y s_N, f = 1/5; b^2 = 0 similarly f = 1/2; converses from P1 s_N = 0
(resp. P2 s_N = 0).  Numerics vcheck (2c).

### AL2-MIX-F4 -- CORRECT
(a) => from (M-b) (P1 eta_z = 0 <=> lambda_j c_j = 0 on J1); <= : K eta_z = (5/3)s_z psi - (2/3)eta_z on span(psi, J2),
vanishing on N gives eta_z = (5/2)s_z s_N and s_z = (5/2)s_z f, f = 2/5.  (b) s_z = sum_a s_a <a|z> = (1/sqrt10)sum_N <a|z>;
||eta_z||^2 = c_z + ||c^1||^2/3 + ||c^2||^2/6 = (5/2)c_z + ||c^1||^2/6 (with ||c^1||^2 + ||c^2||^2 = 9c_z); Cauchy-Schwarz
10c_z <= 3||eta_z||^2 gives ||c^1||^2 >= 5c_z.  (c) sum_z ||c^1_z||^2 = sum_{J1} ||Pi_Z m_j||^2 = m (m_j in S_Z), only
size-3 events contribute; sum_{F4} c_z >= 1 - m/5, c_z <= 1/10.  (d) 3|Z| + 3n4 >= 45 - U(m) >= 40.  (e) ||eta_y||^2 =
c_y + ||b^1||^2/9 + 4||b^2||^2/9 = 5c_y - ||b^1||^2/3; Cauchy-Schwarz => ||b^1||^2 <= 15(1 - 2/n)c_y; c_y = 1/10;
sum_y ||b^1_y||^2 = m; at most one event of size 2 or 5; exact maximum 153/20 (reproduced independently) => m <= 7.

### AL2-MASS-F4 -- CORRECT
c_z = 1/(10(1+t_z)) from 10c_z = 1 - ||q_z||^2; <g_z|g_z'> = 0 = <zeta|zeta'> + <q|q'> (main part and Z'' orthogonal),
<zeta|zeta'> = x x'(6k-8)/16 => <tau|tau'> = (4-3k)/8; t t' >= W^2/64 =: p0 <= 1 (and t_z > 0 for all z in F4 when
n4 >= 2).  g(t) = 1/(1+t) + t/(t+p): unique critical point t = sqrt p, value 2/(1+sqrt p), ends 1; sup over p >= p0 is
2/(1+sqrt p0) = 16/(8+|W|) (for p >= 1 the sup is 1 <= that).  Summation over pairs (each z in n4 - 1 pairs) and
|W| >= 1 give (8/9)n4; with sum_{F4} c_z >= 1 - m/5: n4 >= (45/4)(1 - m/5).  Numerics: agent's check_pair (rerun) and my
grid (3f).

### AL2-1111-CLASS -- CORRECT (notation remark)
dim Z'' = 1: conj(tau_z)tau_z' = (4-3k)/8 real, nonzero => common phase, eps_z eps_z' = sign(4-3k): same class iff
k <= 1.  Packing re-derived (sum r_p = 24, sum C(r_p,2) >= 18 > 15; five sets: sum C(r_p,2) <= 10 forces r_p = 2,
sum_{p in N'} r_p = 8 < 10) and confirmed by brute force (3e).  Coverage: an A-pair lies in <= 1 neighbourhood per class;
every cross-class event pair shares >= C(2,2) = 1 A-pair and a doubly covered A-pair determines its two events, so
distinct covered pairs <= 6n4 - n+n- + 3(11 - n4); 3n4 - n+n- = 9 - (3-n+)(3-n-).  psi-orthogonality: psi = sum s_z g_z,
e perp psi; s_z t_z = tau_z/(sqrt10(1+|tau_z|^2)) on F4; Cauchy-Schwarz on size-3 events with |t_z|^2 = 1 - 10c_z.
Remark: inside the last formula "t_z" means |tau_z|^2 (the t_z of AL2-MASS-F4), while the same sentence defines
t_z = <e|g_z>; the intended statement is (1/10)(sum_{F4} eps_z sqrt(T_z)/(1+T_z))^2 <= X3(n3 - 10X3), T_z := |tau_z|^2.
Tightness 20/81 for (5,0), m = 3 reproduced exactly (3g).

### AL2-DIMV -- CORRECT
P1 psi = 0 and (M-b).  m = 8: 1_N - (2/5)1 lies in the line ker P1 cap 1^perp; a multiple lambda != 1 would need
{3lambda/5, -2lambda/5} inside {3/5, -2/5}, impossible, so all size-4 neighbourhoods coincide.  m = 7: 1, 1_N1, 1_N2 are
independent (|N1 u N2| <= 8 < 10), so they span ker P1; a third 4-set is atom-constant with a - b - c + d = 0 (if
N1 cap N2 is empty the constraint disappears but the size-4 unions of the atoms (4,4,2) are still only N1, N2); the 0/1
solutions have sizes 0, 4 (N1, N2), 6, 6, 10.

### AL2-1111-MIX -- CORRECT (computer-assisted part exact, reproduced independently)
m = 1: n4 >= 8 needs (4,4) (a 5-class empties the other class), product 1 > U(1) - 3 = -2.  m = 2: mass n4 >= 7; coverage
survivors (4,3), (5,2), (5,3); (4,3): (1/6)(9*16/9 + 12*16/10) = 88/15 = 5.867 < 6; the others die by five-packing.
m = 7: <= 2 distinct size-4 neighbourhoods and Sum_N (k_N - 1) <= 1 give n4 <= 3, coverage gives n4 >= 3, the only
n4 = 3 survivor is (3,0) (pairwise k <= 1, three distinct sets) -- contradiction (also a twin pair plus a third event is
impossible directly: the third event would need |N1 cap N2| <= 1 and >= 2).  m = 8: n4 <= 2 < 4 <= n4.  My own exact
scan (vcheck (3c)) agrees with count_mix2.log.

### AL2-1012-MIX -- CORRECT (computer-assisted part exact, reproduced independently)
(a) Ysec = 0 => c_y = 1/10; (Y,A) has the same nine blocks, no sectors, anti-bisectors -m_j with Pi_Z(-m_j) = -m_j,
Pi_Z p_j = 0.  (b) c^1 is frame independent (sign only), F4(a) in both frames.  (c) both sums equal
(2 sqrt10/(5 s_z))(s_z, lambda_j c_j); Phi = alpha^* omega (checked numerically, vcheck (1)), alpha unitary =>
Phi 1_{N_Y} = 1_{N_A}.  (d) F4(e).  (e) coverage >= 41: twins 36, n4 in {3,4} <= 39, n4 <= 4 by (S2); n4 = 2, k <= 2
(k = 3 gives 39); P1 = I - P_V; exact P_V recomputed with Fractions: k = 0 only the rest pair has (P1)_ab = -1/2 and the
32 cross-atom pairs exceed 30; k = 1, 2 no -1/2 entry and 33 resp. 34 pairs exceed 30.  The hand formula
P_V = sum 1 1^T/n - w w^T/||w||^2 with w = (1/n_al)(1,-1,-1,1) is the weighted normal of V inside the atom space: correct.

### AL2-LOWRANK -- CORRECT
K = (5/3)P - (2/3)I + P1/3, 4K' = 5P - I - 3P1 (recomputed); K'G_AY = [<a|Pi_Z|y>], K G_AZ = [<a|Pi_Y|z>] (AL2-DICH in
matrix form); triangle-freeness gives T_Y = (I + 4K')G_AY = (5P - 3P1)G_AY and T_Z = (2I + 3K)G_AZ = (5P + P1)G_AZ;
(5P - 3P1)K = 5P + P1 and G_AY = K Phi (alpha^* diag(1,-kappa) alpha alpha^* diag(1,-1) beta = alpha^* diag(1,kappa) beta).
G_AY (K invertible, Phi co-isometry) and G_AZ (G G^* = M_Z > 0) have full row rank, so rank = rank(5P + P1) = m + 1.
(10,12): (5P + P1)1_{N_A(z)} = 5 (4/10) 1 = 2*1.  Operator identities checked in vcheck (2a).

## Adversarial notes (16:28 UTC)
* Counterexample hunt: every identity that can be tested without a genuine aligned realization was tested (synthetic
  subspace models with complex block phases and non-orthogonal sectors; mixed flat models in generic and forced
  position; exact projector computations; brute-force packing).  No failure.  The zero-pattern steps (edge/non-edge
  dichotomy, zero blocks, level sets, coverage counts) were re-derived by hand; the general triangle-free facts they
  rest on hold on all 21 genuine test realizations (vgenuine.log).
* Logical dependencies checked: R3-AL-CALC, R3-AL3, AL-SPERNER-YZ (S2), AL-FORMS (F1) are round-4 verified and say what
  is used (block maps, (L), level sets phi(N) = 1 with C_N > 0, Parseval main parts and Sum_N (k_N - 1) <= |Z| - 10,
  G_AY = K Phi).  The mixed profile is indeed outside the AL-NI boxes (AL-NI needs ALL kappa_j in one box).
* Scope (as the agent says): nothing here touches the non-mixed aligned case outside AL-NI; open: (11,11) mixed
  m = 3..6, (10,12) mixed m = 1..6.

## SUMMARY TABLE (16:29 UTC)
| claim            | status claimed     | verdict  | note |
|------------------|--------------------|----------|------|
| AL2-DICH         | proved             | correct  | six formulas + eta forms re-derived; synthetic 1.5e-15 |
| AL2-ZB           | proved             | correct  | precision: general bound |Y|+|Z|-10+min(dim Ysec, dim Z''); "= 12" presumes |Y|+|Z| = 22 |
| AL2-MIX          | proved             | correct  | closed forms, (M-a)-(M-d), U(m) exact |
| AL2-MIX-Z10      | proved             | correct  | (12,10) mixed excluded, any d |
| AL2-MIX-Y        | proved             | correct  | Gram values recomputed, none vanish |
| AL2-MIX-F4       | proved             | correct  | 153/20 reproduced exactly |
| AL2-MASS-F4      | proved             | correct  | calculus lemma re-derived, grid check |
| AL2-1111-CLASS   | proved             | correct  | notation clash: t_z in the psi-bound means |tau_z|^2; packing brute-forced |
| AL2-DIMV         | proved             | correct  | atom argument incl. the empty-intersection case |
| AL2-1111-MIX     | computer-assisted  | correct  | exact scan reproduced independently (m = 1, 2); m = 7, 8 by hand |
| AL2-1012-MIX     | computer-assisted  | correct  | P1 = I - P_V recomputed with Fractions; 32/33/34 > 30 |
| AL2-LOWRANK      | proved             | correct  | operator identities checked |
Finished 16:29 UTC (deadline 17:08).

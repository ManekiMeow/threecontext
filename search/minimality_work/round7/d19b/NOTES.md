# NOTES d19b (round 7, direction d19b: dimension 19)

Start: 2026-12-25 06:29:25 UTC
Deadline: 2026-12-25 07:39:25 UTC (70 min working time)

## Log
- 06:29-06:33 read CONTEXT2-7, round6/d19/NOTES.md, verify-d19/VERDICTS.md, exclusions/13 Props 3.82-3.85.
- 06:34-06:50 degree-one exploration (entries 1-2); 06:50-07:06 proofs and checks (entries 3-6); 07:05 final report.

## entry 1 (06:34): first observations for a degree-one event in d = 19 (to be proved/checked)
Setting: d = 19, a in A, N_B(a) = {b}; w_a = g_a - s_a psi, U' = A' cap w_a^perp (8-dim), delta := 2c_a/(1-c_a) <= 1/12.
(O1) On A' = C w^_a (+) U' (w^_a = w_a/|w_a|): ||E w^_a||^2 = (1-9c_a)/(4(1-c_a)), tr(P_U' E^2) = delta (Prop 3.83(e)):
     E on S_A is "near rank one" with line w^_a.
(O2) (Ky Fan) N := B' + C' - 1/2 on W has eigenvalues 1/2 +- kappa_j(BC); for v in U' (subset A'), E v = N v.  So
     sum of the 8 smallest (kappa_j(BC) - 1/2)^2 <= tr(P_U' N^2) = delta = 2c_a/(1-c_a) <= 1/12.
(O3) Rayleigh: e_a^T M e_a with M = Gram of Pi_A Pi_B Pi_A in the A-basis: w^_a has <w^_a|B'|w^_a> = q :=
     c_a(1-c_b)/(c_b(1-c_a)); so min_j kappa_j(AB)^2 <= q.

## entry 2 (06:47): exploration summary (dead ends and the near-trine picture)
* R6-MIN route for the window (idea 1): DEAD END quantitatively.  The margin of the R6-MIN aggregated inequality is
  12/n - 1 = 1/5 (n = 10), but at eps = 9c_a = 9/25 its LINEAR terms alone ((23/24)eps = 0.345) exceed it, and the
  t-term (t = tr P9 E, |t| up to ~4 sqrt(c_a) = 0.8, coefficient ~1) is far larger.  Degree one does not shrink the
  E-budget on span(A9) materially: tr(P9 E^2) = 9c_a/4 in general, of which 2c_a/(1-c_a) sits on the 8-dim U'
  (Prop 3.83(e)).  So closing the window needs a genuinely global argument, not a refinement of R6-MIN.
* Local identities at a and b all reduce to known ones (Lemma 1.1, edge formula, <w_a|B'C'|w_a> = -c_a, triple identity):
  checked by hand, no new information (list in final report).
* Picture: a degree-one event makes E near rank one on S_A with line w^_a = w_a/|w_a| (E w^_a has norm^2
  (1-9c_a)/(4(1-c_a)), the 8-dim complement U' only tr E^2 = 2c_a/(1-c_a)); by Ky Fan the pair (B, C) has eight
  cosines near 1/2 and U' lies near span(m_1..m_8) (blocks of (B, C)) when the ninth cosine deviates: a perturbation
  of the eight-trine shape (i) of Lemma 3.5 on the A-side; but w^_a may carry up to ~1/4 of its weight on p_1..p_8, so
  the configuration is NOT close to shape (i) in general.

## entry 3 (06:53): three proved statements (proofs in the final report) and checks
* DEG1-KF [PROVED]: d = 19, N_B(a) = {b}, U' = A' cap w_a^perp, delta = 2c_a/(1-c_a).  With the (B,C) blocks (k_j,p_j,m_j):
  tr(P_U'E^2) = sum_j (1/2+k_j)^2 <p_j|P_U'|p_j> + (1/2-k_j)^2 <m_j|P_U'|m_j> = delta, hence (Ky Fan) the eight smallest
  (k_j - 1/2)^2 sum to <= delta <= 1/12, sum_j <p_j|P_U'|p_j> <= 4 delta, (1/2-k_j)^2 <m_j|P_U'|m_j> <= delta.
* DEG1-LINE [PROVED]: E g_x = -(s_a s_x/(1-c_a)) E g_a + E v_x (v_x = P_U' g_x, sum |E v_x|^2 = delta) for x in A9;
  T_ax = 2 s_a s_x/(1-c_a) + <E g_a|E v_x>; Re T_ax <= 0 for at most one x in A9.
* DEG1-COL [PROVED]: c_b - c_a - m[3c_b - c_a(1-3c_b)/(1-c_a)] = 2 s_b Re<E P_U' psi_M|g_b> (M = N_A(b) - a, m = m(M));
  |N_A(b)| = 2 => c_a > rho_* c_b, rho_* = (86 - 8 sqrt 70)/81 = 0.23540, and c_b < 0.0981.
* check_deg1.py / check_deg1.log: 40 synthetic d = 19 models with a degree-one basis choice (block identity 7e-13,
  decompositions <= 4e-15, Ky Fan gap >= 0), column identity on 1598 (event, context) pairs of 21 test realizations (3e-15).

## entry 4 (06:58): KF19 (general form, any event) and its check
The Ky Fan step does not need degree one: for ANY event x of a context X (d = 19), Lambda_8(YZ) <= 2c_x/(1-c_x)
(Prop 3.83(e)'s computation holds for every event of a 10-event context); subset version for T subset X.
check_kf19.py / .log: projection model of exclusions/03 (E^2 = 1/36 on W, all c = 1/10; Lemma 1.1 holds there):
tr(P_U'E^2) = 2c/(1-c) to 4e-16; equality Lambda_8 = 2/9 for the partner pair with cosines 1/3, strict (0.174) for the
others; |T| = 3 version: equality to 3e-16.
* Attempted chain (degree one => near-trine planes => E on B' near rank one along w^_b => c_b small): the errors are of
  the same order as the effect (theta >= 4 delta, zeta/q ~ 8 c_b), so it closes nothing; recorded as a dead end.

## entry 5 (07:03): DEG1-NB (neighbourhood size of b) and checks
consts.py / consts.log: exact roots rho_n; check_colb.py / check_colb.log: the general (any edge a ~ b) form of the
identity behind DEG1-COL holds on 5566 edges of the 21 test realizations to 3e-15.

## entry 6 (07:06): DEG1-LINE(e) and check_line.py (see final report)

==========================================================================================================================
# FINAL REPORT (round7/d19b, written 07:05-07:09 UTC; returned via StructuredOutput)

Setting throughout: d = 19, contexts A, B, C with 10 events each, all c > 0. Notation of exclusions/13: s_x = sqrt(c_x),
u_x = 1 - 9c_x = 4|E g_x|^2 (Lemma 1.1), E = F - 3/2 - (3/2)P, W = psi^perp (dim 18), X' = S_X - C psi (dim 9),
w_x = g_x - s_x psi, psi_T = sum_{x in T} s_x g_x, m(T) = sum_{x in T} c_x.  For the pair (Y, Z) of the other two
contexts, (k_j, p_j, m_j), j = 1..9, are the blocks of (Y', Z'): cosines k_j in [0,1], unit vectors with
(Y' + Z') p_j = (1 + k_j) p_j, (Y' + Z') m_j = (1 - k_j) m_j.  Lambda_r(YZ) := sum of the r smallest (k_j - 1/2)^2.

Result: dimension 19 is NOT excluded.  New proved structure: KF19 (a spectral constraint from every single event),
DEG1-KF, DEG1-LINE, DEG1-COL and DEG1-NB (the neighbourhood of the partner b of a degree-one event).
Open: the window 1/326 < c_a <= 1/25 for a degree-one event; contexts with r_X >= 3.

## KF19 [PROVED]  (any event, no degree hypothesis)
Statement. Let x be an event of X, T a subset of X with t = |T| and m(T) < 1.  Then
  Lambda_{9-t}(YZ) <= (1/4) sum_{y in X - T} u_y - |E psi_T|^2/(1 - m(T)),
and for T = {x}:  Lambda_8(YZ) <= tr(P_{U'} E^2) = 2c_x/(1 - c_x), U' = X' cap w_x^perp, with the block identity
  tr(P_{U'} E^2) = sum_j (1/2 + k_j)^2 <p_j|P_{U'}|p_j> + (1/2 - k_j)^2 <m_j|P_{U'}|m_j>.          (KF-B)
For T = empty: Lambda_9(YZ) = sum_j (k_j - 1/2)^2 <= 1/4.
Proof. (1) E psi = (3 - 3/2 - 3/2) psi = 0, so E maps into W and E psi_{X-T} = -E psi_T.
(2) For v in X': Pi_X v = v, Pi_Y v = Y'v, Pi_Z v = Z'v (v is orthogonal to psi), Pv = 0, so E v = N v with
    N := Y' + Z' - 1/2 (an operator on W).  Hence |E v|^2 = <v|N^2|v> and tr(P_U E^2) = tr(P_U N^2) for U in X'.
(3) U'_T := span{g_y : y not in T} cap psi^perp.  The orthogonal projection of psi to span{g_y : y not in T} is
    psi_{X-T} (orthonormal g_y), which is nonzero since |psi_{X-T}|^2 = 1 - m(T) > 0; so U'_T = span{g_y: y not in T}
    minus C psi_{X-T}, dim U'_T = 9 - t, U'_T in X', and
    tr(P_{U'_T} E^2) = sum_{y not in T} |E g_y|^2 - |E psi_{X-T}|^2/(1 - m(T)) = (1/4) sum_{y not in T} u_y - |E psi_T|^2/(1 - m(T)).
    For T = {x}: sum_{y != x} u_y = 1 - u_x = 9c_x (sum over a 10-event context of u is 10 - 9 = 1) and
    |E psi_x|^2 = c_x u_x/4, giving 9c_x/4 - c_x(1 - 9c_x)/(4(1 - c_x)) = 2c_x/(1 - c_x)  (the computation of
    Prop 3.83(e), which uses no degree hypothesis).
(4) Spectrum of N on W.  dim Y' = dim Z' = 9 = dim W / 2.  By the two-subspace (Halmos) decomposition W is the
    orthogonal sum of 2-dim generic blocks span(p_j, m_j) with cosine k_j in (0,1), of Y' cap Z' together with
    Y'^perp cap Z'^perp (equal dimensions since dim Y' + dim Z' = dim W; pair them as blocks with k = 1), and of
    Y' cap Z'^perp together with Y'^perp cap Z' (equal dimensions since dim Y' = dim Z'; blocks with k = 0).  On each
    block N has eigenvalues 1/2 + k_j (p_j) and 1/2 - k_j (m_j); 9 blocks in total.  (In d = 19 the round-6 notes have
    nine generic blocks for every pair; the proof does not need it.)  So N^2 has eigenvalues (1/2 +- k_j)^2, and since
    (1/2 - k_j)^2 <= 1/4 <= (1/2 + k_i)^2 for all i, j, the nine smallest eigenvalues of N^2 are the (1/2 - k_j)^2.
    Expanding P_{U'} in the eigenbasis gives (KF-B).
(5) Ky Fan: for an r-dim U in W, tr(P_U N^2) >= sum of the r smallest eigenvalues = Lambda_r(YZ).  Combine with (3).
Checks. check_deg1.py (40 synthetic d = 19 subspace models, half complex; the algebraic part (KF-B) to 7e-13,
tr(P_U'E^2) - Lambda_8 >= 0 always); check_kf19.py on the projection model of exclusions/03 (E^2 = 1/36 on W, all
c = 1/10, Lemma 1.1 holds): tr(P_U'E^2) = 2c/(1-c) to 4e-16 for all 30 events and 5 random event bases; equality
Lambda_8 = 2/9 for the context whose partner pair has all cosines 1/3, strict (gap 0.174) for the other two; |T| = 3
version holds with equality to 3e-16 in the extremal context.

## DEG1-KF [PROVED]  (degree one => eight near-half cosines of the other pair)
Statement. If N_B(a) = {b} (a in A), put delta = 2c_a/(1 - c_a).  Then delta <= 1/12 and, with (k_j) the (B,C)
cosines and U' = A' cap w_a^perp:
 (a) Lambda_8(BC) <= delta <= 1/12;  (b) sum_j <p_j|P_U'|p_j> <= 4 delta <= 1/3;
 (c) (1/2 - k_j)^2 <m_j|P_U'|m_j> <= delta for each j;  (d) every x in A - a has c_x >= 1/9 - c_a >= 16/225,
     so u_x <= 9 c_a <= 9/25.
Proof. c_a <= 1/25 by Prop 3.83(b), so delta <= (2/25)/(24/25) = 1/12.  (a) is KF19 with T = {a}; (b), (c) are
(KF-B) = delta with all terms >= 0 and (1/2 + k_j)^2 >= 1/4.  (d): the other nine c_x sum to 1 - c_a and each is
<= 1/9 (u >= 0), so each is >= 1 - c_a - 8/9.
Checks: as KF19.

## DEG1-LINE [PROVED]  (the line of a; 3-paths from a)
Statement. For two events a != x of a context A:
 (a) E g_x = -(s_a s_x/(1 - c_a)) E g_a + E v_x with v_x = P_U' g_x, and sum_{x != a} |E v_x|^2 = 2c_a/(1 - c_a);
 (b) T_ax := <g_a|(Pi_B Pi_C + Pi_C Pi_B)|g_x> = 2 s_a s_x/(1 - c_a) + <E g_a|E v_x>;
 (c) Z_a := {x != a : Re T_ax <= 0} has m(Z_a) <= (1 - c_a)(1 - 9c_a)/8 < 1/8;
 (d) if N_B(a) = {b}: |Z_a| <= 1, so a is joined by 3-paths (T_ax != 0, Prop 3.72) to at least 8 of the 9 other
     events of A, and Re T_ax > 0 for them.
Proof. (a) S_A = C psi + C w^_a + U' orthogonally (w^_a = w_a/sqrt(1-c_a)); <psi|g_x> = s_x and
<w^_a|g_x> = (<g_a|g_x> - s_a s_x)/sqrt(1-c_a) = -s_a s_x/sqrt(1-c_a).  Apply E (E psi = 0, E w^_a = E g_a/sqrt(1-c_a)).
sum_{x != a} |v_x><v_x| = P_U'(Pi_A - |g_a><g_a|)P_U' = P_U' (U' is in S_A and orthogonal to g_a), so the sum is
tr(P_U' E^2) = 2c_a/(1-c_a) (KF19 step 3).  (b) Prop 3.72 algebra: T_ax = <E g_a|E g_x> + (9/4) s_a s_x for
orthonormal g_a, g_x in S_A; insert (a) and |E g_a|^2 = (1 - 9c_a)/4:
(s_a s_x/4)(9 - (1 - 9c_a)/(1 - c_a)) = 2 s_a s_x/(1 - c_a).  (c) For x in Z_a, Cauchy-Schwarz gives
2 s_a s_x/(1-c_a) <= |E g_a||E v_x| = (sqrt(u_a)/2)|E v_x| (if u_a = 0, Z_a is empty), so
|E v_x|^2 >= 16 c_a c_x/((1-c_a)^2 u_a); sum over Z_a and use (a).  (d) By DEG1-KF(d) two elements of Z_a have mass
>= 2(1/9 - c_a), and 8(2/9 - 2c_a) - (1 - c_a)(1 - 9c_a) = 7/9 - 6c_a - 9c_a^2 > 0 for c_a <= 1/25.
 (e) (any event, d = 19) if u_a <= 4/163 then Z_a is empty: Re T_ax > 0 for all nine x != a.
Proof of (e): x in Z_a has c_x <= m(Z_a) <= (1 - c_a)u_a/8 <= 1/326, against R6-MIN (c > 1/326 in d = 19).
Checks. check_deg1.py: (a) to 4e-15, sum |E v_x|^2 = tr(P_U'E^2) to 3e-15, T_ax = <Eg_a|Eg_x> + 9/4 s_a s_x to 1e-15,
Prop 3.83(e) general form to 3e-15 (synthetic models).  check_line.py (rlz.py realizations, Lemma 1.1 holds there):
(b) on 10332 ordered pairs to 3e-15; (c) in the form m(Z_a) <= (1-c_a)^2 u_a tau_a/(16 c_a) (tau_a = tr(P_U'E^2), any
context size; = (1-c_a)u_a/8 for 10-event contexts) holds for every event (max excess 7e-16, 104 pairs with Re T <= 0).

## PRIOR-COLID [PROVED]  (column identity; one line from the edge formula)
Statement. For y in Y and another context X: s_y(1 - 3 f_X(y)) = 2 <g_y|E psi_{N_X(y)}>, f_X(y) = m(N_X(y)).
Proof. psi in S_X gives s_y = <g_y|psi> = sum_{x in N_X(y)} <g_y|g_x> s_x; the edge formula (step 1 of the proof of
Lemma 3.54, triangle-freeness) <g_y|g_x> = 3 s_x s_y + 2<g_y|E|g_x> on edges gives the claim.
Check: check_deg1.py part 2, 1598 (event, context) pairs of the 21 rlz.py realizations (base, extra, split), 3e-15.

## DEG1-COL [PROVED]  (the identity at b)
Statement. N_B(a) = {b}, M := N_A(b) - a, m := m(M), K := 3c_b - c_a(1 - 3c_b)/(1 - c_a).  Then 0 < K <= 3c_b,
  c_b - c_a - m K = 2 s_b Re <E P_U' psi_M | g_b>,   (imaginary part 0)
  |c_b - c_a - m K| <= 2 s_b sqrt(m - m^2/(1 - c_a)) sqrt(2c_a(1 - c_b)/(1 - c_a))  (also <= s_b sqrt(u_b) sqrt(m - m^2/(1-c_a))).
Proof. a is in N_A(b) since <g_b|g_a> = s_a/s_b != 0 (Prop 3.83(a)).  By DEG1-LINE(a) summed with weights s_x over M,
E psi_M = -(s_a m/(1 - c_a)) E g_a + E P_U' psi_M.  The edge formula at the edge (a, b) and Prop 3.83(a) give
<g_b|E|g_a> = (s_a/s_b - 3 s_a s_b)/2 = (s_a/(2 s_b))(1 - 3c_b).  Insert in PRIOR-COLID at y = b, X = A
(f_A(b) = c_a + m) and multiply by s_b: c_b(1 - 3c_a - 3m) = c_a(1 - m/(1 - c_a))(1 - 3c_b) + 2 s_b <g_b|E P_U' psi_M>,
which rearranges to the identity.  Bound: E P_U' psi_M lies in W, so |<E P_U' psi_M|g_b>| <= |E P_U'|_op |P_U' psi_M|
sqrt(1 - c_b) with |E P_U'|_op^2 <= tr(P_U' E^2) = delta, and |P_U' psi_M|^2 = m - m^2 - (s_a m)^2/(1 - c_a)
= m - m^2/(1 - c_a) (components of psi_M along psi and w^_a are m and -s_a m/sqrt(1-c_a)).  K > 0 since
c_a(1-3c_b)/(1-c_a) < c_b (c_a < c_b <= 1/9); K <= 3c_b since c_b <= 1/9.
Checks. check_deg1.py: E psi_M decomposition and |P_U'psi_M|^2 formula to 4e-16; check_colb.py: the general form
s_b(1 - 3c_a - 3m) = 2 s_a(1 - m/(1-c_a)) <E g_a|g_b> + 2<E P_U'psi_M|g_b> for every edge a ~ b (no degree hypothesis)
on 5566 edges of the 21 realizations, 3e-15.

## DEG1-NB [PROVED]  (forced neighbourhood size of b)
Statement. N_B(a) = {b}, n := |N_A(b)| (>= 2 by Prop 3.83(f)), rho := c_a/c_b (< 1).  Then
  n = 2  =>  rho > rho_2 = (86 - 8 sqrt 70)/81 = 0.23540, and c_b < 0.09774;
  n = 3  =>  rho > rho_3 = (711 - 36 sqrt 357)/529 = 0.05822;
  n = 5  =>  rho > rho_5 = (101 - 4 sqrt 610)/49 = 0.04505;
  n >= 6 =>  rho > rho_6 = (19 - 3 sqrt 29)/25 = 0.11378.
In particular c_a <= 0.045 c_b forces |N_A(b)| = 4 (for n = 4 the identity carries no information: its left side is
O(c_a) and its bound O(s_a s_b)).
Proof. Each x in M has c_x in [1/9 - c_a, 1/9] (DEG1-KF(d)), so m in [k(1/9 - c_a), k/9] with k = n - 1, and
m <= 1 - c_a.  Write L = c_b - c_a - mK and R for the bound of DEG1-COL; R < 2 s_b sqrt(m(1 - m)) sqrt(2 c_a) since
(1 - c_b)/(1 - c_a) < 1 and m - m^2/(1-c_a) <= m(1 - m); and m - m^2/(1 - c_a) <= (1 - c_a)/4 always.
 k = 1: L >= c_b - c_a - (1/9)(3c_b) = c_b(2/3 - rho); m(1-m) <= 8/81, R < (8/9) s_a s_b = (8/9) c_b sqrt(rho).
 k = 2: L is decreasing in m (K > 0); K <= 3c_b - (2/3)c_a (1 - 3c_b >= 2/3), so L >= c_b/3 - (23/27)c_a;
        m(1-m) <= 14/81, R < (4 sqrt 7/9) s_a s_b.
 k = 4: K >= 3c_b - c_a/(1 - c_a) > 0 and m >= 4/9 - 4c_a > 0, so mK >= (4/3)c_b - 12 c_a c_b - (4/9 - 4c_a)c_a/(1-c_a)
        >= (4/3)c_b - (4/3)c_a - (4/9)c_a (c_b <= 1/9); -L = mK - c_b + c_a >= c_b/3 - (7/9)c_a;
        m(1-m) <= 20/81, R < (4 sqrt 10/9) s_a s_b.
 k >= 5: mK >= 3m c_b - c_a m/(1 - c_a) >= 3m c_b - c_a, so -L >= c_b(3m - 1) >= c_b(2/3 - 15 c_a) >= c_b(2/3 - (5/3)rho);
        R < 2 s_b (1/2) sqrt(2 c_a) = sqrt 2 s_a s_b.
In each case |L| <= R gives alpha rho + beta sqrt(rho) > gamma with (alpha, beta, gamma) = (1, 8/9, 2/3), (23/27,
4 sqrt 7/9, 1/3), (7/9, 4 sqrt 10/9, 1/3), (5/3, sqrt 2, 2/3), i.e. sqrt(rho) > positive root; squares are the rho_n
(consts.py, sympy).  For n = 2: rho_2 c_b/(1 - rho_2 c_b) < c_a/(1 - c_a) <= c_b(1 - 9c_b)/(1 - 3c_b)^2 (Prop 3.83(b));
(1 - 9c)/(1 - 3c)^2 is decreasing on [0, 1/9] (derivative -(3 + 27c)/(1-3c)^3) and rho_2/(1 - rho_2 c) increasing; the
difference is -1.0e-3 < 0 at c = 0.0978 (exact evaluation), so c_b < 0.0978 (root 0.097738).
Checks: the identity and the bound ingredients as in DEG1-COL; constants in consts.log.

## Dead ends (d19b)
1. R6-MIN refinement for the window (degree one: N_B(a) = {b}, p_B(a) = c_a/c_b): margin 12/n - 1 = 1/5; at
   eps = 9c_a = 9/25 the linear terms alone ((23/24) eps = 0.345) exceed it and the t-term (|t| up to 4 sqrt(c_a))
   is larger; degree one barely shrinks the E-budget on span(A - a) (2c_a/(1-c_a) on U' versus 9c_a/4).
2. Local identities at a and b reduce to known ones (Lemma 1.1, edge formula, <w_a|B'C'|w_a> = -c_a, triple identity,
   SEV-GD, sum_x s_x X_ax = s_a); R6-Z9 row a gives Z_ay = -[(3/2)s_a s_y + <E g_a|g_y>] + delta_{yb}(3/2)s_a/s_b and
   nothing new.
3. Perturbative use of shape (i) (rank-one eight-plane): DEG1-KF puts eight (B,C) cosines near 1/2 in l2 (<= 1/12)
   but w^_a may carry up to ~1/4 of its weight on p_1..p_8; Theorem 3.7, Lemma 3.68, Theorem 3.76 are exact-phase /
   connectivity proofs with no stability version.  Approximate Prop 3.84(a) (D-edge phases): aggregate errors
   ~ sqrt(9 delta/4) per edge, as large as the main terms (3/4)s s' ~ 0.075 except near c_a ~ 1/326.
4. Chain degree one => near-trine planes => E on B' near rank one along w^_b => c_b small: errors of the same order
   as the effect (theta >= 4 delta, zeta/q ~ 8 c_b).
5. Covering count (36 pairs of A - a versus <= 30 coverings by B-lines, Frobenius errors) gives c_a >= ~1/122 only if
   all k_y = 3; not a proof.
6. Aggregated PINT (all ten events, with R6-SIG and sum_X tr(Pi_X E) = tr E^2): in the uniform model the two sides
   differ by ~5% (1.11 vs 1.05); too weak without integrality; not pursued.
7. Trine-plane symmetry (n_t common to all contexts, r_Y <= 2 r_X) is already in RK2-RED (round6/rank2); not new.

## Next ideas
1. DEG1-NB forces |N_A(b)| = 4 when c_a <= 0.045 c_b: combine with R6-GOOD8 (pairs of A - a good, neighbourhoods
   incomparable), R6-Z9 (zero blocks |T| + |S| <= 9) and DEG1-LINE(d) for the case n = 4; sharpen rho_n by keeping
   sqrt((1-c_b)/(1-c_a)) and the exact m-range.
2. Close the remaining regime rho > 0.045: there c_a > 0.045 c_b, and DEG1-COL/KF19 at b (T = {b} in B) bound the
   (A,C) spectrum by 2c_b/(1-c_b); a second identity at a (column identity at a w.r.t. C) might pin c_a.
3. Sum KF19 over all events and all T of size <= 2 in all three contexts, together with Lemma 3.73(d) and R6-SIG,
   as a small SDP in aggregated quantities (sum (k_j - 1/2)^2, block weights) with an exact certificate.
4. A stability version of Theorem 3.7 / Lemma 3.68 for the near-eight-plane structure Lambda_8 <= 1/12.

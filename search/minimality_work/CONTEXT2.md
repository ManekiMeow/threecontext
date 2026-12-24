# Briefing: minimality of the 33-event three-context GHZ paradox H33

Repository (read-only for you): /home/user/threecontext . Main file RESULTS.md (§1.2–1.3 = minimality bounds,
§3 = all proved exclusions with proof ideas). Full proofs: exclusions/01-basic-bounds.md, 02-projection-bound.md,
03-dimension-19.md, 04-support-structure.md, 05-uniform-probabilities.md, 06-near-rigidity.md,
07-transfer-aligned.md, 08-scalar-defect.md, 09-symmetry.md, 10-linear-incidence.md, 11-dimension-duality.md,
12-search-campaigns.md. Read 01, 02, 03 and the §3 summary in RESULTS.md before anything else.

## The problem
A three-context GHZ graph is a graph H (vertices = events, edges = NON-orthogonal pairs) that is triangle-free,
3-colourable with colour classes A, B, C (the contexts) and has theta(complement of H) = 3. Equivalently: unit
vectors g_x in C^d and a unit state psi such that each context is an orthonormal set with psi in its span,
g_x is orthogonal to g_y for every non-edge, and no triple (a,b,c) is pairwise non-orthogonal.
Notation: c_x = |<psi|g_x>|^2 > 0, s_x = sqrt(c_x) (rephase so <psi|g_x> = s_x > 0), Pi_k = projector onto
S_k = span of context k, F = Pi_A + Pi_B + Pi_C, P = |psi><psi|, E = F - 3/2 - (3/2)P (so E psi = 0),
A' = Pi_A - P etc. (projectors of rank |A|-1 on W = psi^perp). For graph-level (event-count) questions real
vectors suffice; for dimension questions complex realizations count.

Known (all proved, see files): every c_x <= 1/9 and ||E g_x||^2 = (1 - 9 c_x)/4 (Lemma 1.1); a 9-event context
forces the others to have >= 12 events, and (9,12,12) is exactly H33 (Theorem 1.2); so n >= 30. Projection bound
8 Re tr(ABC) >= rk A + rk B + rk C - 2D (Lemma 1.4) gives n <= 2d - 7 and d >= max context + 8; d = 19 forces
exactly 30 events in contexts (10,10,10) (Theorem 1.6). H33 = AG(2,3): 9 points (c = 1/9) + two copies of the 12
lines (c = 1/12), dimension 20, unique realization.
OPEN: n_min in [30,33], d_min in [19,20]. Sub-33 context partitions still open: (10,10,10), (10,10,11),
(10,10,12), (10,11,11). Excluding (10,10,10) in dimension 19 alone gives d_min = 20.

## New tools and facts from this session (verify before relying on them; proofs are short)
1. Pair reduction. Let Gamma = H[A u B] (bipartite). Let H_Gamma = Gamma plus one vertex per maximal independent
   set R of Gamma (R must meet both A and B... any maximal independent set), joined to the vertices of R.
   H -> H_Gamma is a homomorphism (send c to a maximal R containing N(c); twins in C merge into one vector), so
   theta_bar(H) <= theta_bar(H_Gamma) <= 3. Hence: a GHZ graph with contexts A, B exists iff some bipartite
   Gamma on |A| + |B| vertices has theta_bar(H_Gamma) = 3 ("Gamma is extendable"); the third context is then a
   set of maximal independent sets. Dual form: theta_bar(H_Gamma) < 3 iff there are unit vectors w_x (x in A u B)
   with <w_x|w_y> = -kappa on edges of Gamma, kappa > 1/2, such that for every maximal independent R some unit
   vector has inner product -kappa with all w_x, x in R (i.e. kappa^2 1^T Z_RR^{-1} 1 <= 1, Z = Gram of w).
   Code: /tmp/claude-0/s/787916103361/scratchpad/min30/pair.py (class Pair(N).solve() = exact value of
   theta_bar(H_Gamma) for a 0/1 biadjacency N, cutting-plane over the R's; ~3-10 s for 10x10).
2. Numerical findings with it (all from pieces of the projective plane PG(2,3) = remove points and lines):
   * (10,10): best piece = PG(2,3) minus a triangle (3 non-collinear points) and its 3 sides: value 2.99450 < 3.
     Its optimum uses ~56 third-context events of probability ~0.024 each, although each single third-context
     event could have c up to D(R) ~ 0.1 (D defined in item 4): the third context is limited COLLECTIVELY.
     All 38 classes of (10,10) PG pieces and 36 (10,10) pairs obtained by deleting vertices from extendable
     (10,11), (11,11), (10,12) pairs stay below 3 (best 2.9945). Conjecture: no two contexts have 10 events each
     (|I_k| + |I_l| >= 21 for every two contexts; with Theorem 1.2 this reads 9 -> 12, 10 -> 11). It would give
     d_min = 20 and leave only (10,11,11) below 33 events.
   * (10,11): EXTENDABLE (value 3 to 1e-9): A = the 9 points of AG(2,3) plus one point at infinity P (P lies on
     the 3 lines of one parallel class), B = the 12 affine lines minus one line not through P. Greedy elimination
     of third-context events reaches a GHZ graph with contexts (10,11,29) (50 events, max-rank realization rank 48).
   * (11,11): five extendable classes; greedy gives contexts (11,11,16) (38 events, max-rank realization rank 36).
   * (10,12): four extendable classes (one is the edge blow-up of H33 of Proposition 1.10).
   So pair-level arguments cannot exclude (10,11,11): there the SIZE of the third context must be used.
   Files (JSON, in the scratchpad min30/ folder): example_10_11_0.json, example_11_11_0.json (adjacency,
   context, prob, gram of a numerical realization), pg1010_realization.json (near-miss (10,10) pair with its
   optimal large third context; NOT a GHZ realization), minC_*.json. H33 exact: search/h33.py, search/affine_ghz.py.
   Best 30-event support found by earlier searches: search/best30_support.json (theta 2.93747).
3. Exact per-event identities. For x in context k with other contexts l, m let Q_x = projector onto
   span{g_y : y in N_l(x)} (+) span{g_y : y in N_m(x)} (orthogonal sum by triangle-freeness), R_x = 2Q_x - 1.
   Then (Pi_l + Pi_m) g_x = Q_x g_x, and E g_x = (1/2)(R_x g_x - 3 s_x psi). With psi~_x := R_x psi =
   2 psi_l^x + 2 psi_m^x - psi (psi_l^x = sum_{y in N_l(x)} s_y g_y), psi~_x is a unit vector with
   <psi~_x|g_x> = 3 s_x; g_x is rigid (c_x = 1/9) iff g_x = psi~_x.
4. Single-event distance bound. V_x := orthogonal complement of span{g_y : y in I_l u I_m, y not adjacent to x}.
   Then g_x in V_x and c_x <= D(x) := ||P_{V_x} psi||^2 (because psi~_x = 3 psi modulo V_x^perp). In d = 19
   any 19 of the 20 vectors of two contexts form a basis (the only relation is psi = sum s_a g_a = sum s_b g_b,
   with all coefficients nonzero), so dim V_x = |N_l(x)| + |N_m(x)| - 1.
5. Reflection about a context. R_C = 2 Pi_C - 1. Phi_ab = <a|R_C|b> (A x B matrix) is a contraction with
   Phi s_B = s_A; Phi = 2K - G where G_ab = <a|b> (supported on A-B edges) and K_ab = <a|Pi_C|b> (supported on
   non-edges: G o K = 0 entrywise by triangle-freeness). With eps_ab = -1 on edges, +1 on non-edges,
   u_a := psi - 2 psi_B^a in S_B is a unit vector and <u_a|R_C g_a> = 3 s_a (one-line proof of c_a <= 1/9).
   Consequences: ||Phi||_F^2 = tr(Pi_A Pi_B) + 4 tr(Pi_C Pi_A Pi_C Pi_B) >= 9; with Y = 3 D_sA eps D_sB:
   <Phi, Y> = 9 and ||Phi - Y||_F^2 = ||Phi||_F^2 - 9 <= min(|A|,|B|) - 9; ||D_sA eps D_sB||_trace >= 3.
   Also the A-B block of E is E_AB = (1/2)(G + 2K) - (3/2) s_A s_B^T, so ||G + 2K - 3 s s^T||_F^2 <= |A| - 9.
6. 3-path identity. X := (<a|Pi_B Pi_C|a'>)_{a,a' in A} = G_AB G_BC G_CA has zero diagonal and
   X + X^dagger = (9/4) s s^T - I/4 + (E^2)_AA, where (E^2)_AA = (<a|E^2|a'>) is PSD, has s in its kernel and
   trace (|A| - 9)/4. Also with M_B = (<a|Pi_B|a'>), M_C likewise: M_B + M_C = I/2 + (3/2) s s^T + E_AA and
   M_B - M_C = (Pi_A {Pi_B - Pi_C, E} Pi_A) in the A-basis (so M_B = M_C when the context A is rigid).
7. Lemma 1.4 holds for all positive contractions 0 <= A, B, C <= 1 (the expression is affine in each argument;
   extreme points are projectors). Checked numerically.
8. Dimension 19 (contexts (10,10,10)). For every pair (k,l): S_k cap S_l = span psi, S_k + S_l = C^19, the
   10x10 Gram block G_kl is invertible with singular values 1 and kappa_1..kappa_9 in (0,1). In the block basis of
   (B', C') (2-dim blocks with lines u_j in B', v_j in C', <u_j|v_j> = kappa_j, p_j ~ u_j + v_j, m_j ~ u_j - v_j):
   B' + C' = sum (1+kappa_j)|p_j><p_j| + (1-kappa_j)|m_j><m_j|; with pi_j = <p_j|A'|p_j>, mu_j = 1 - <m_j|A'|m_j>
   (sum pi = sum mu) the identity tr(A'B'C') = -1 becomes
   sum_j (kappa_j - 1/2)^2 + sum_j kappa_j[(1-kappa_j) mu_j + (1+kappa_j) pi_j] = 1/4,
   and for each a in A: ||E g_a||^2 = sum_j (kappa_j - 1/2)^2 |<m_j|g_a>|^2 + (kappa_j + 1/2)^2 |<p_j|g_a>|^2.
   As a configuration of three subspaces without metric it is psi (+) 9 copies of "three lines in a plane".
9. Edge-maximality caveat: adding an edge between non-adjacent vertices of different contexts with no common
   neighbour keeps a graph GHZ, so GRAPHS can be assumed edge-maximal; but the non-orthogonality graph of a given
   REALIZATION need not be edge-maximal (Corollary 3.4 is the robust version).

## Rules
* The user wants CLEVER EXCLUSIONS (conceptual or short computer-assisted proofs with exact certificates), NOT
  brute-force searches or enumerations of supports/graphs. Numerical work is only for checking a lemma or
  conjecture on known examples (H33, H36, the new examples above, near-miss supports) or for small exact
  certificates.
* Every claimed statement needs a complete proof. Mark anything weaker as conjecture or numerical evidence.
  Before claiming a statement, test it numerically on H33 (must hold, often with equality) and on the new
  examples (10,11,29) and (11,11,16) where applicable: a "theorem" that fails on them is wrong.
* Compute economically: 4 cores shared by several agents. Use OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; each
  script should finish in about a minute. Write files only under
  /tmp/claude-0/s/787916103361/scratchpad/min30/<your-direction>/ . Do NOT edit the repository, do not run git.
* Stay within the mathematics of the problem (no applications such as games or protocols).


## ROUND 2 UPDATE (read this first; it supersedes item 2's open questions)
New results, proved and committed to the repository: exclusions/13-pair-reduction.md and RESULTS.md section 3.10.
READ exclusions/13-pair-reduction.md COMPLETELY before working. Summary:
* Theorem 3.53 (pair-intersection bound). For contexts X, Y (third Z), with principal-angle blocks (kappa_j, p_j, m_j)
  of S_X - psi and S_Y - psi, cap = (S_X cap S_Y) - psi, sigma_XY = sum_j kappa_j(1-kappa_j) - 2:
  sum_j kappa_j(1-kappa_j)(1-<m_j|Pi_Z|m_j>) + sum_j kappa_j(1+kappa_j)<p_j|Pi_Z|p_j> + 2 tr(Pi_Z P_cap) = sigma_XY >= 0,
  so >= 8 blocks and dim(S_X cap S_Y) <= min(|X|,|Y|) - 8; at equality: 8 blocks with kappa = 1/2 (trines), no
  X-sector, Pi_Z m_j = m_j, Pi_Z p_j = 0, Pi_Z perp cap. Per event g of Z:
  sum_j kappa_j(1-kappa_j)|<m_j|g>|^2 = 2c_g + sum_j kappa_j(1+kappa_j)|<p_j|g>|^2 + 2||P_cap g||^2.
* Lemma 3.54 (ten-event counting under hypothesis (H)) and Theorem 3.55: if |X| = 10 and dim(S_X cap S_Y) = 2 then the
  third context has >= 12 events (AG(2,3) pattern at 12); if dim(S_X cap S_Y) = |X| - 8 and |Z| = 10 then |X| >= 12.
* Corollary 3.56: a 10-event context A and a context of <= 11 events force S_A cap S_C = C psi (C the third), hence
  d >= |C| + 9. So (10,10,12) needs d >= 21; in (10,10,10), (10,10,11) all pairwise intersections are C psi; in
  (10,11,11) the 10-context meets both others only in psi, dim(S_B cap S_C) <= 2, and in d = 20:
  S_A + S_B = S_A + S_C = C^20, dim(S_B cap S_C) = 2.
* Proposition 3.57 (exact certificates): GHZ graphs with contexts (10,11,29), (11,11,16), (11,11,14) exist
  (search/pair_examples/ghz_*.json; realizations via search/pair_intersection.py's certified()). So pair-level
  arguments cannot exclude (10,11,11) or (11,11,11).
* Test realizations for any claim: search/pair_intersection.py provides h33(), blowup("point-C"/"point-B"/"B-C")
  (contexts (10,12,13), (10,13,12), (9,13,13) in d = 21: these attain the equality cases) and certified(tag) for tag in
  10_11_29, 11_11_16, 11_11_14 (exact realizations, accuracy 1e-15). Import it with
  sys.path.insert(0, '/home/user/threecontext/search'); from pair_intersection import h33, blowup, certified, pair_blocks.
* What remains: all open partitions (10,10,10), (10,10,11), (10,10,12) [d >= 21 now], (10,11,11) live in the regime
  where every pair with a 10-event context has k = 1 (so 9 blocks for a (10, >=10) pair, sigma <= 1/4).

## CACHING RULE (mandatory)
Your session can be cut off at any moment by a usage limit; only files survive. Keep a running log
round2/<your-key>/NOTES.md (under the min30 scratchpad folder): after every significant step (a lemma proved or
refuted, a numerical check, a dead end, a new idea), append a short dated entry with the exact statement, its status
and the proof or evidence. Write the final structured report ALSO into NOTES.md before returning it.

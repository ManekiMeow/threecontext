# Expansion area: strict expansion, pair list, one-step pairs, far pairs (E1 to E6)

R = search/unequal. "facts.md" = exclusions/14-ten-ten-ten/facts.md (audited).
Own programs are in ../programs/expansion; all of them use integers or fractions, except h33_test.py (numerical control).

**Result.** No error and no gap. All facts on the list hold for real and complex vectors, for zero-valued added edges, with the constants used in the programs.
Three things turned out simpler than in the notes:

* At degrees 3 to 5 the pair list needs strict expansion only for the complements (5,5) and (4,6). Both have a short hand proof. The four matrices are not needed for the pair list (they are correct).
* The row "at most b-2-d_B far partners" follows at degrees >= 3 from an elementary bound; the certificates of FAR_GROUPS.md are not needed for it (they are correct).
* The rows of E5 and E6 are empty or follow from "every degree is at least 3".

| id | fact | verdict |
|---|---|---|
| E1 | strict expansion, any sizes | ok |
| E2.1 - E2.4 | the four conditions on pair types are necessary | ok |
| E2.5 | no further filter is active at degrees 3..5 | ok |
| E3.1 - E3.5 | one-step pairs: 4/25, 73/500, one partner, 2 ordered pairs; double exchange 37/200 | ok |
| E4.1, E4.2 | far partners <= b-2-d_B; <= 10 ordered far pairs in a ten | ok |
| E5 | types with b-5 common neighbours | none at degrees 3..5, rows empty |
| E6 | trivial rows of `conditional` | ok (trivial) |

## 0. Setting used everywhere

f_i = weighted event vectors, sum over each context = psi, |psi| = 1, |f_i|^2 = <psi|f_i> = p_i > 0. S = support graph, G = triangle-free extension (maximal where said).
"Not adjacent in G" implies "orthogonal", so every hypothesis below formulated in G also holds in S. All inner products are real parts, taken after projecting; Re<.,.> is a real inner product, so Bessel and Cauchy-Schwarz apply unchanged in the complex case.
Cited and re-derived: p_i <= 1/9; for a single neighbour p <= 1/25 (from p_x <= q(1-9q)/(1-5q) and (15q-1)^2 >= 0); a context of nine forces at least twelve events in both others (facts.md 1, 2, 8; none of them uses context sizes).
For v = sum of n events of one context and P, Q = projections onto the two others: V_i = 2(P+Q)f_i - f_i has |V_i|^2 = p_i because Pf_i is orthogonal to Qf_i; hence |v|^2 + 8<Pv|Qv> = |sum V_i|^2 <= n|v|^2, i.e.

    (0)   8<Pv|Qv> <= (n-1)|v|^2 .

## E1. Strict expansion (SHIFTED_HALL.md)

**Statement.** A, B two contexts of sizes a, b of a positive realization, third context of any size. S in A, T in B nonempty, all overlaps on S x T zero, v = a-|S|, m = b-|T|. Then v+m >= 11 or (v,m) is (9,1) or (1,9).

**Used in** profiles.py:29 `room`, :37 `rectangle`, called in :54 (lists of one event), :101 (two events), :103 (union against common list), :113-114 (cross pairs).
`room(n,s,k)`: s events of a context of n confined to k columns; with M = s+10-n the test is k >= max(1, M + 1 if 2<=M<=8). Here v = n-s, so v+k >= 11 means k >= M+1; (v,k) = (9,1) is M = 1, k = 1; (1,9) is M = 9, k = 9; s = n gives k = b >= 10. So the function is exactly the statement.

**Proof, points checked.** Brackets [x,y] = 9 Re<x|y>, q_i = 9p_i <= 1, P = projection onto the third context.

1. v, m >= 1: an event of S has a neighbour in B (its amplitude is not 0).
2. m = 1. All events of S have the same single neighbour y. The merged event sees only y in B. A triangle M,y,z would need z ~ y and z ~ s for some s in S, but s ~ y already, a triangle in G. So the merger is a realization in which M has a single neighbour, p(M) <= 1/25, and the v other events have mass >= 24/25, so v >= 216/25, v >= 9. The same for v = 1.
3. v, m >= 2 and v+m <= 10. Since a, b >= 9 one may keep S and shrink T to m' = 10-v (2 <= m' <= 8, |T'| = b-m' >= 1). After transposing 2 <= m <= 5, v = 10-m.
   U = B\T, X = sum over S, Y = sum over U, d = |X|^2, u = |Y|^2, c = [PX,PY]. [X,Y] = [X,psi] = d, so u-d = |X-Y|^2 >= 0. d >= 9-v = m-1, u <= m.
4. Basic inequality. For j in U: Z_j = V_j-(X+h psi)/m. For i in S of degree k_i (all neighbours in U): the sum over j ~ i of [Z_j,f_i] is q_i(1-(1+h)k_i/m), because [V_j,f_i] = [f_j,f_i] on edges. Bessel for each j, Cauchy-Schwarz for each i:
   kappa d <= m sum|Z_j|^2 = 9h^2+(2h-1)d+(m-6h)u-4c, kappa = min over 1<=k<=m of (m-(1+h)k)^2/(mk); 4c = |P(X+Y)|^2-|P(X-Y)|^2 >= (d+u)^2/9-(u-d).
   The same for T and its m' = 10-m columns A\S with (d,u) replaced by (9-u,9-d). The number of events in S and T never enters.
5. m = 5: h = 1, kappa = 1/15: (d+u)^2/9 <= 9-d/15 < 9, so d+u < 9; the complement gives d+u > 9. Contradiction.
6. m = 4: h = 3/4, kappa = 1/32, tangent at 27/4: 0 <= 81/8-(65/32)d-u. Complement 6: h = 4/3, kappa = 1/18, tangent at 45/4: 0 <= 481/16-(17/9)(9-u)-(7/2)(9-d). Twice the first plus the second: 0 <= 29/16-9d/16-u/9 <= -5/24, since u >= d >= 3. Contradiction.
7. m = 2, 3. *Some z in A\S meets U.* Otherwise d = u, X = Y, and also psi-X = psi-Y. Take L = Y (k = m events of U) and L = psi-X (k = 10-m events of A\S), r = |L|^2; the opposite projection fixes L, so the sum of the V_i is L+2PL and kr >= r+8|PL|^2 >= r+8r^2/9, r <= 9(k-1)/8. The two masses add to 9, the two bounds also (9*8/8). So equality holds: PL = (r/9)psi, all V_i of the side equal (L+2r psi/9)/k. For an opposite event e of the same component, summing [V_i,f_e] = [f_i,f_e] over its neighbours gives q_e, so deg(e) (1+2r/9)/k = 1 and deg(e) = 4k/(k+3). For k = 8 this is 32/11, for k = 7 it is 14/5. Contradiction (T is not empty).
8. *Certificates.* Rows of S are summed in groups with the same contact set in U (2^m-1 groups, empty groups = zero vectors). For i, j in one group [Pf_i,Tf_j] = 0: a neighbour c of i in the third context and a neighbour u of j in U would, with i ~ u, form a triangle if c ~ u. So [P_i,T_i] = 0 also holds for groups. z meets exactly column 0, or at least columns 0 and 1 (no condition on column 2). R = psi - (displayed rows) consists of v-1 = 9-m original events, and (0) gives W = 8[PR,QR]-(8-m)|R|^2 <= 0, W = 9m-(8+m) sum q_i + 8 sum [P_i,T_j].
   For each of the four cases tr(MG) = 2sW modulo the listed identities and M is positive definite, G_00 = 9, so W > 0. Contradiction.

**Own checks.** hall_check.py: every bracket is rewritten by the rules into a normal form (different from the predecessor's elimination); tr(MG)-2sW has no term left in all four cases; all 19+19+34+34 = 106 leading minors are positive (Bareiss, integers). The predecessor's check_hall.py, run on the present data file (identical to the one he used), agrees. h33_test.py: in H33 with one point split (sizes 10, 12, 12) the smallest v+m over all zero rectangles is 12.

**Second proof for the cases that matter** (hall_second.py). With all other conditions of E2 imposed and degrees 3..5, strictness excludes only two things: the degrees (5,5) of an event of the eleven, complement (5,5); and 24 ordered pair types, all with complement (4,6). Each of the 24 has two lists of five with four common events on one side and a union with exactly four events outside on the other. So steps 1 and 3 to 6 suffice for the pair list, and for the label 34 strict expansion is not needed there at all.
For completeness: the audited proof for three columns (facts.md 10.4) uses only |U| = 3 and |A\S| = 7, not |S| = 3; case 2 there must be written with the three events of U instead of S. I repeated its expansion with symbols: (10.4) + (4/21)(10.5) + (80/9)S1 + S2 = -9/961+(67/3255)d-(65/2604)u-c_K t_r < 0 for K = 1, 2, 3, and case 2 gives -1/14. So also the cover (3,7) has a proof without matrices for all sizes.

**Other uses.** In the modules reachable from joint_five.py only profiles.py tests expansion. Some notes behind other rows cite it:
JOINT_SQUARES.md:17 (five rows of a ten in five columns of the other ten, complement (5,5)), THREE_BY_FOUR.md:79 (four events of a ten see five of the eleven, complement (6,4)),
JOINT_FIVE_MARKS.md:47 (only d_B+d_C <= b+c-10, which is elementary, see E4.1), MIXED_LOW_REVERSE.md:74 and SIX_LOW.md:14 (events with two neighbours). All five applications have the hypotheses of E1. The further notes that mention it (MIXED_HIGH*, EDGE_27, LOW_COST, TWO_SEVENS and others) were not read.

**Verdict: ok.** Real and complex, all sizes, zero-valued added edges (a zero rectangle of G is one of S).

## E2. The pair list (JOINT_INDEX.md, "Profile coverage before the first row")

Realization of sizes (10,10,11), p_i > 0, G maximal, all degrees towards one other context in {3,4,5}. For an event of the context of size a the targets have sizes b, c.

* **E2.1** i+j <= b+c-11 for the two degrees of one event. N_B(x) x N_C(x) has no edge (triangle), complements b-i, c-j >= 5, so the exceptions of E1 do not occur. This excludes exactly (5,5) in the eleven.
* **E2.2** Marks in different contexts: adjacent if and only if no common neighbour (not both: triangle; not neither: the edge could be added). The common count h runs from 0 to the smaller degree; the union has at most 10 events, so it always fits. If adjacent, each mark is taken out of the other's recorded cell. No further condition: the rectangles tested at profiles.py:113-114 are parts of those of E2.1.
* **E2.3** Marks i, j in one context. If y is in N_B(i) but not in N_B(j), maximality gives a common neighbour c in C of y and j; c is not adjacent to i (triangle i,y,c). So c is in N_C(j) but not in N_C(i). Hence N_B(i) is contained in N_B(j) if and only if N_C(j) is contained in N_C(i).
  Equal lists on one side are therefore equal on both sides. Then f_i+f_j replaces the two events: G with i and j identified is triangle-free and contains the new support, all probabilities stay positive, psi is unchanged. New sizes (9,10,11): impossible, a nine forces twelve in both others. Or (10,10,10): excluded by the audited theorem. So lists are never equal.
* **E2.4** u = size of the union on the B side, h > 0 common neighbours on the C side. No common neighbour is adjacent to an event of the union (triangle). So its B list, at least three events, lies in the b-u others: b-u >= 3; two different common neighbours have different lists (E2.3), and three places carry only one list: b-u >= 4 for h >= 2. (Four places carry five lists, and h <= 4, since h = 5 would mean equal lists.) E1 for the union against the common list: complements b-u >= 3 and c-h >= 5, no exception, u+h <= b+c-11. The same with B, C exchanged.

**E2.5 No further filter** (pair_check.py, own enumeration written from the four conditions as worded here). For all ten labels the set equals joint_five.py:47 `records`: 611, 979, 1073, 1034, 1511, 1486, 1856, 2420, 761, 1171.
Stage by stage for degrees 3..4 and 3..5: `profiles.catalog` already equals the four conditions (611 and 2420), and joint_catalog.py:15 `keep`, :38 `prune`, joint_screen.py:37 `direct`, :119 `valid` and the last `prune` remove nothing. So no probability cap acts as a filter. For the restricted labels the final `prune` also removes nothing (the pruned set equals the four conditions with the label).
no_filter.py: the rows "-r_p >= 0" of joint_counts.py `cell_caps` (not enough different lists) never occur (30,344 cells).

**Verdict: ok** for E2.1 to E2.5.

## E3. One-step pairs (ONE_STEP.md)

A = a ten, B, C of any size. Private counts of a pair on one side: (elements only in the first list, only in the second). One-step on a side: {0,1}. `one_step(p)` (joint_counts.py:53) counts the sides on which the pair is one-step.

| id | statement | used in | row |
|---|---|---|---|
| E3.1 | one-step on at least one side: p_i+p_j < 4/25 | joint_counts.py:73 | 8r-5t >= 0, t = 10(p_i+p_j) |
| E3.2 | one-step on both sides: p_i+p_j < 73/500 | joint_counts.py:73 | 73r-50t >= 0 |
| E3.3 | an event has at most one one-step partner, both sides together | joint_counts.py:129 | root - (a-1) sum >= 0, with weights 1 and 10p_i |
| E3.4 | a ten has at most one one-step pair, i.e. two ordered ones | joint_counts.py:160 | 2 - a(a-1) sum >= 0 |
| E3.5 | private counts (1,1) on both sides: p_i+p_j < 37/200 | joint_strength.py:30-31 | 37r-20t >= 0 |

All rows are restricted to a = 10 (joint_counts.py:69, :123, :154; joint_strength.py:22) and to `minimal=True`, which joint_five.py:62 uses.

**The inequality system.** Marked events x, y (z) of the ten, the rest of the ten as one group (8 or 7 events), the events of B and of C grouped by their exact adjacency to the marked events; the group "adjacent to none" and every group without a stated size may have any size, also zero. Vectors f_g = sum of a group, R_t f_g = projection onto the span of the group t.
Rows, each derived again: spans of groups are orthogonal inside a context, if a marked event is not adjacent to the group, or if a B group and a C group have a common marked neighbour; <x|R_g f_b> = <x|f_b> and <x|f_g> = sum over b of one other context of <x|R_g f_b> for x in the span of g; projections of one event onto different groups are orthogonal; 0 <= 9p_g <= n_g; masses add to 1; (0) for unions of groups of known size; and for the group i of n events
  p_i sum_e Gram(e, R_g e) - Gram(f_i, R_g f_i) >= 0 (f_i is a combination of the unit events e with coefficients of square sum p_i), where the first matrix has the entries n p_i at the top, tau_g in the first row and on the diagonal and 0 elsewhere. |entries| <= 1, 0 <= tau_g <= n p_i <= 8, so the coordinate bound 10 is right.

**Own check** (small_certs.py). The rows were generated by my own program; every equation, inequality and matrix entry of one_step.py is one of them (no exception in any of the ten tests), and my own integer checker finds constant + 10 sum|coefficients| < 0 for all ten certificates (constants about -1e20, errors below 4.4e18).
h33_test.py: the author's rows, evaluated for 48 choices of two or three marked events in the split H33 (sizes 10, 12, 12; real, and complex after a random unitary and phase): equations 2e-15, smallest inequality -2e-15, smallest eigenvalue -1e-15.

**From the tests to the statements.** Order the ten by i < j iff N_B(i) is contained in N_B(j) (iff N_C(j) is contained in N_C(i)). No equal lists (E2.3).

* E3.1, E3.2: tests 1 and 2 with B masks {x} once, {y} never, and C masks {x} never, {y} arbitrary or once. If the pair is one-step on the C side only, exchange the names B, C.
* E3.5: test 8 (masks {x}, {y} once on both sides).
* Two disjoint one-step pairs cost 2(2-9*4/25) = 28/25 of the total deficit sum(1-9p_i) = 1. Impossible.
* Two one-step pairs with a common event x: (a) the three events form a chain. The ends of a strict chain differ by at least 2 on both sides, so the two neighbouring pairs are one-step; tests 3, 4 exclude a strict chain with a single one-step inclusion (after reversing the order and exchanging B, C the single difference is mask {y,z} in B or mask {x} in C). (b) x below y and z, y and z incomparable: both one-step in B: the two added events differ (otherwise y, z have equal lists), masks {y}, {z} once, {y,z} absent, test 5. Both in C: the two omitted events differ, masks {x,y}, {x,z} once, {x} absent, test 6. One in B, one in C: with y the one in B, mask {y} once, {y,z} absent (otherwise y below z), {x} absent in C (otherwise z above y), test 7. (c) x above y and z: exchange B and C.
  one_step_logic.py runs over all contents (0, 1, at least 2) of the seven masks on both sides: 1836 configurations of three events contain two one-step pairs, all of them are covered by tests 3 to 7.

So there is at most one one-step pair in a ten; E3.3 and E3.4 follow. (JOINT_SQUARES.md:19 cites E3.4 as well, with the right hypothesis: maximal extension, one per ten.) At degrees 3..5 there are 32 ordered one-step types (16 on one side, 16 on both), for degrees 3..4 four.

**Verdict: ok.** (Tests 9 and 10 of the file, three mutual exchanges, are also verified; they are not used in the rows on my list.)

## E4. Far pairs (FAR_GROUPS.md, exclusions/21-far-pairs.md)

Far = no common neighbour in B and none in C (joint_counts.py:57). A pair far in G is far in S.

**E4.1** An event x of a ten has at most b-2-d_B(x) far partners. Row joint_counts.py:125, weights 1 and 10p_x, both orders of the targets.

*Elementary proof for degrees >= 3.* U = far partners of x, h = |U|, W = the other 9-h events, eta = f_x + sum over W, q = p_x, S and S' = sums of f over N_B(x) and N_C(x), alpha = |S|^2, beta = |S'|^2. No neighbour of x is adjacent to U, so <S|eta> = alpha, <S'|eta> = beta. S, S', eta-S-S' are orthogonal and have the overlaps sqrt q, sqrt q, -sqrt q with g_x. Bessel: q(1/alpha+1/beta+1/(|eta|^2-alpha-beta)) <= 1, so alpha+beta < |eta|^2-q = p(W) <= (9-h)/9. The caps on the non-neighbours give alpha+beta >= (d_B+d_C+18-b-c)/9 (b, c = sizes of B, C). Hence

    d_B+d_C+h <= b+c-10 .

For (10,10,11) and d_B, d_C >= 3 this gives d_B+h <= 8 for both targets, which is at most b-2. This holds in every triangle-free extension.

*The note's proof* is correct, too. The 13x13 Gram matrix, all equations, the caps and (0) for U and for psi-x-U were rebuilt (small_certs.py: no deviating row, all eleven certificates valid with coordinate bound 1). The table .77, .62, .47, .35, .23 is below (8-h)/9, the least neighbour mass if d_B+h >= b-1. h <= 5 comes from E4.2.

**E4.2** A ten has at most five far pairs, ten ordered ones. Row joint_counts.py:155. Proposition 3.93a, sections 1 to 3, any sizes of B and C; checked line by line, all numbers exact (far_exact.py). Here c = p_x for an event x of largest far degree h, U = its far partners, W = the other 9-h events, m = number of far pairs:

* sum of p_j over the far partners of i is <= u_i = 1-9p_i (facts.md 9(j)); multiplied out and summed over A: 2m <= 9 + sum d_i u_i <= 9+h (d_i = far degrees). For i = x: 8c <= R = p(W).
* h <= 5: V = (P_B+P_C)g_x is orthogonal to U; D = |V|^2 < 1; <psi_W|V> = sqrt c (2-D), c/R <= D(1-D)/(2-D)^2, and 1 < 2-D <= 3R/2+sqrt(R d/c)/2 <= k/3 with k = 9-h, d = k-9R <= kc. So k >= 4.
* m = 7 needs h = 5 and all far degrees equal to 5, but 14 is not divisible by 5. m = 6, h = 3: a complete graph on four events, d = 0, R = 2/3, contradicts 1 < 3R/2.
* m = 6, h = 4: 5c >= 2(1-c)/5 (two disjoint edges) or 5c >= 30(1-c)/79 (path; weights 8/79, 7/79, 8/79), impossible for c <= 5/72 (25/72 against 67/180 and 335/948).
* m = 6, h = 5, c <= 1/18, j = number of ends of the sixth edge in U: j = 2: d/c <= 3/5, 2-D < 1. j = 1: c >= 2/41, c/R >= 9/82 > 1539/14161 = value at D = .81, so 2-D > 1.19, but d/c <= 22/9 gives 2-D < 1.19. j = 0: c/R >= 9/76 > 1/9 = value at D = .8, so 2-D > 1.2, but 19/30+sqrt(1/5)+1/9 < 1.2.

**Verdict: ok** (E4.1 has a second, elementary proof).

## E5. Rows with p.counts[1][2] == b-5

joint_counts.py:74-75 (1090/711, 8/5), :126, :156-158. For b = 10 five common neighbours mean two equal lists of five, excluded by E2.3; for b = 11 six common neighbours exceed the degree bound. counts_rows.py: no such type among the 2420 (or 611); the largest common count is 4. So :75 produces no row, :126 is root >= 0, :157 is 2 >= 0.
**Verdict: out of scope** (these rows do not use UNIQUE_COMMON.md and PAIR_FIVE.md at degrees 3..5; I did not check the two notes).

## E6. The other rows of joint_counts.conditional

counts_rows.py runs `conditional` on the real pair types with free frequencies r_p. A row that is linear in the frequencies of the partners in A, B, C follows from r_p >= 0 and "partner frequencies in each context add to the root frequency" if and only if min_A+min_B+min_C of its coefficients is >= 0.

| line | row | at degrees 3..5 |
|---|---|---|
| 109 | edges >= 30 between the tens, >= 28 between ten and eleven | trivial: ten events of degree >= 3 give 30, eleven give 33. The value 26 (:83) does not occur for (10,10,11) |
| 120 | at most 4 (6) events of degree <= 2 towards a target | trivial, there are none |
| 124 | at most 6 events of a ten with a degree <= 2 | trivial |
| 127 | some B neighbour of the root has C degree >= 2 | trivial: d_B >= 3 neighbours, all of degree >= 3 |
| 134 | mass t minus the overlaps with B neighbours of C degree 1 | trivial: no such neighbours, t >= 0 |
| 126 | see E5 | trivial |
| 137-140 | root of degree 2 | does not occur |

**Verdict: ok.**

**Not on my list, but not trivial at degrees 3..5** (to be covered by the other areas): :66 caps, :68 cell caps (constants 71/64 and 10/9 of `budget`), :111 at most 47 edges between the tens, :114 an event of degree <= 4 in each ten, :117 not all degrees between the tens are 3, not all are 4, :144 the simplex cost at degree 3.

## Programs

hall_check.py (E1), hall_second.py (E1, second proof and the list of complements needed), pair_check.py and no_filter.py (E2), small_certs.py (E3, E4: own rows and own integer checker for 21 certificates), one_step_logic.py (E3 case distinction), far_exact.py (E4.2 and deficits), counts_rows.py (E5, E6), h33_test.py (numerical control). Each runs in a few seconds with `python3 <file>`; output in logs/.

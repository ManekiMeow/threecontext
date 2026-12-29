# No paradox with three contexts of ten events

Full proof for [RESULTS.md](../RESULTS.md) §1.4. It is computer-assisted: everything except the last step is proved by
hand, and the last step is a contradiction between 195,546 linear conditions, certified by exact integers.

**Statements:** Theorem 1.16, Corollary 1.17, Corollary 1.18.

**Computation files:** [`search/ten_ten_ten/`](../search/ten_ten_ten/README.md) (programs, certificates, logs).

**Appendices** (directory [`14-ten-ten-ten/`](14-ten-ten-ten/)):

* [facts](14-ten-ten-ten/facts.md): all facts of section 3 except the spectral bounds, and Corollary 1.17
* [incidence](14-ten-ten-ten/incidence.md): the two spectral bounds (its section 5), and the first of the seven groups of conditions
* [base](14-ten-ten-ten/base.md), [types](14-ten-ten-ten/types.md), [energies](14-ten-ten-ten/energies.md),
  [angles](14-ten-ten-ten/angles.md), [paths](14-ten-ten-ten/paths.md), [words](14-ten-ten-ten/words.md): the other six groups of conditions
* [checker](14-ten-ten-ten/checker.md): why the check of the certificates is sound, and the second verification

The appendices write p_i for the probability |⟨g_i|ψ⟩|², called c_i in RESULTS.md, and P_X for the projection Π_X onto the
span of a context X.

---
## 1. Statements

**Theorem 1.16.** No three-context GHZ paradox has three contexts of ten events, in any dimension, over the real or the
complex numbers.

**Corollary 1.17.**
* (a) Every three-context GHZ paradox has at least 31 events. So n_min ∈ [31, 33].
* (b) Every three-context GHZ paradox needs dimension at least 20. H33 has dimension 20, so **d_min = 20**.
* (c) A paradox with fewer than 33 events of positive probability has contexts (10,10,11), (10,10,12) or (10,11,11).

**Corollary 1.18 (four bases).** Let four orthonormal bases of ℂ^d have a K4-free non-orthogonality graph. Then d ≥ 20, and
every ray is non-orthogonal to at least 31 rays of the other three bases.

*Proof of the corollaries from the theorem.* Events of probability 0 may be deleted (facts, section 4).

(a), (c) If a context has nine events, the other two have at least twelve each, so there are at least 33 events. Otherwise every
context has at least ten events (Lemma 1.1, Theorem 1.2; facts, section 2). So there are at least 30 events, 30 only with contexts
(10,10,10), and the sizes with 31 or 32 events are those in (c). Theorem 1.16 excludes (10,10,10).

(b) n ≤ 2d − 7 (Corollary 1.5) and n ≥ 30 give d ≥ 19. Dimension 19 forces three contexts of ten events (Theorem 1.6; facts, section 3),
which Theorem 1.16 excludes. H33 is a paradox in dimension 20 (§1.1; facts, (c4)).

(1.18) Let w be a ray. Its non-orthogonal rays in the other three bases form a triangle-free graph, because a triangle together with w
would be a K4. Each of these bases spans ℂ^d, so w is in the span of the rays of each basis that are not orthogonal to w. This is a
three-context paradox with state w, and Corollary 1.17 applies to it. ∎

## 2. How the proof works

Suppose there is a paradox with state ψ and contexts A, B, C of ten events each. Events are unit vectors g_i, orthonormal within a
context. p_i = |⟨g_i|ψ⟩|² and f_i = g_i⟨g_i|ψ⟩, so the f_i of each context sum to ψ. All p_i are positive, since otherwise fewer
than 30 events would do.

1. **Graph.** Join two events of different contexts when they are not orthogonal. This graph has no triangle. Add edges as long as no
   triangle appears. All facts below hold for the completed graph (facts, section 4), and events that are not adjacent are orthogonal.
2. **Averages.** Take a random order (A,B,C) of the contexts, a random event i of the first one and a random partner j, either another event of A
   or an event of B. The expectation of a quantity such as |⟨g_i|g_j⟩|², restricted to pairs (i, j) of a given type, is a number. The *type*
   says whether i and j are adjacent and, for every context, how many further events are adjacent to i only, to j only and to both.
   Such averages form a vector x with 152,959 entries, including x_0 = 1.
3. **Conditions.** The entries of x satisfy linear equations (one sum over pairs or triples of events written in two ways), linear inequalities
   (averages of products of nonnegative factors) and Gram conditions (averages of Gram matrices are positive semidefinite). Each kind of
   condition is proved by hand from the facts of section 3.
4. **Contradiction.** The conditions have no common solution. A certificate multiplies them by explicit integers and integer matrices; the
   sum says 0 ≤ −1 + (a remainder smaller than 1).

There are two cases, each with its own certificate: no event of the completed graph has a single neighbour in another context ("noleaf"), or at least
one event has ("leaf").

The idea behind the averages: the graph is unknown, and there are far too many graphs to list them. The averages keep only how often each local
pattern occurs, and all conditions are linear in them. So one finite calculation treats all graphs and all dimensions at once.

## 3. Facts about a paradox with contexts of ten events

The conditions use only the following facts. The numbers are those cited in the appendices. "Neighbour" refers to the completed graph.

1. **Probabilities.** p_i ≤ 1/9. More precisely ‖E g_i‖² = (1 − 9p_i)/4 with E = F − (3/2)(1 + |ψ⟩⟨ψ|), F = P_A + P_B + P_C (Lemma 1.1; facts, section 1).
2. **Paths.** Any two events i, j of one context are joined by a path i – y – z – j through the two other contexts. So no two events of a
   context have the same neighbours in another context (Proposition 3.14; facts, section 5).
3. **Pairs without a path.** If the path in fact 2 does not exist for one of the two orders of the other contexts, then p_i + p_j < 8/45. If x has
   no common neighbour with any event of a set M in its own context, then 9p_x + Σ_{j∈M} p_j ≤ 1 (Proposition 3.92, Proposition 3.93; facts, section 9).
4. **Single neighbours.** If y is the only neighbour of x in some context, then p_x ≤ p_y(1 − 9p_y)/(1 − 5p_y) ≤ 1/25. The right-hand side is concave
   in p_y, and two of its tangents are used: 4p_x + 9p_y ≤ 1 and 625p_x + 495p_y ≤ 64. A context has at most one such event x
   (Proposition 3.83; facts, section 8).
5. **Degree caps.** Let x and y be the total probabilities of the neighbours of i in the two other contexts. Then
   1/p_i ≥ 1/x + 1/y + 1/(1 − x − y). With a neighbours in a context, (a − 1)/9 ≤ x ≤ a/9. This bounds p_i by a number that depends only on the two degrees
   (facts, section 6, with the table; `elem.py caps` checks it exactly).
6. **Expansion.** For 2 ≤ s ≤ 8, any s events of one context have at least s + 1 neighbours in each other context. For s = 1, 9, 10 they have at
   least s (facts, sections 7 and 10).
7. **Maximality.** Two events of different contexts are adjacent or have a common neighbour in the third context, and never both. So the
   neighbours of an event in one context determine those in the other (facts, section 11).
8. **Spectrum.** The sum of |⟨g_i|g_j⟩|² over all ordered pairs of events from different contexts is at most 81/4, and F ≤ 41/20 on the orthogonal
   complement of ψ (incidence, section 5; Corollary 3.48h and note 106 of the branch `research/ghz-pair-reflection`).

Facts 1, 3 and 4 (except its last sentence) hold for all paradoxes. Facts 2, 5, 6, 8 and the last sentence of 4 use that the contexts have ten events. No fact assumes a dimension.

Fact 6 is the strongest input on the graph. Its proof for s = 2 needs a 9 × 9 integer matrix with positive minors, and for s = 3 two explicit
squares; both identities are short enough to be checked by hand.

## 4. Variables and conditions

**Types.** Facts 2, 4, 6 and 7 leave 3,234 types of pairs, up to exchanging i with j and the names of contexts, and 1,646 types if no event has a
single neighbour in another context. Every pair of a genuine paradox has a type of this list (types, Theorem 2). Four programs written
independently of the model (facts, types, checker, second audit) give the same list.

**Variables.** Averages over the pairs (i, j) of a type, over the events i with given numbers of neighbours, or over up to four events with a given graph, of
* the indicator of the type (its frequency);
* 10 Re⟨u|v⟩ for u, v among ψ, f_i, f_j, the sums of f_y over the events y adjacent to i only, to j only or to both, and first and second
  projections of these vectors onto the contexts;
* products of two such numbers, for example p_i p_j, p_i|⟨g_i|g_j⟩|², |⟨g_j|P_X|g_i⟩|²;
* Re⟨g_i|W|g_i⟩ for products W of up to six of the projections P_A, P_B, P_C.

`definitions.py` is the exact definition: it computes every variable from thirty vectors and a graph.

**Conditions.** 27,630 equations, 147,730 inequalities and 20,186 Gram blocks. They come from 145 lines of the model programs.
[`lines.txt`](../search/ten_ten_ten/lines.txt) lists these lines, and the appendices state and prove each line for all paradoxes with contexts of ten events:

| program | what the conditions say | rows | proof |
|---|---|---|---|
| `model.py` | moments of up to four events; Gram matrix of ψ, f_i, f_j and the sums over the classes of other events | 125,302 | base |
| `projections.py`, `twice.py` | the same with first and second projections; sums over partners; passing to the pair (i, k) through a middle event | 9,066 | base |
| `elem.py` | frequencies and degree counts; facts 3, 4 and 5 for single pairs | 10,158 | types |
| `marginals.py`, `fan.py` | partners that share a neighbour with i, counted at that neighbour | 2,908 | types |
| `d19.py`, `variance19.py` | sums of \|⟨g_i\|g_j⟩\|² and p_i p_j over neighbours; deficits 1 − 9p | 4,171 | energies |
| `curvature.py`, `pair_charge.py` | entries of 4E²: \|⟨g_i\|4E²\|g_j⟩\|² ≤ (1 − 9p_i)(1 − 9p_j) | 11,552 | energies |
| `coupled.py`, `pencil.py`, `fastcancel.py`, `adjacent_mass.py` | overlaps ⟨g_i\|P_X\|g_j⟩ through a third context; the sum of fact 8; four-cycles; mass of a neighbourhood | 22,783 | angles |
| `swapped.py`, `swapped_twice.py`, `pathcov.py`, `wedges.py` | exchange of the partner with a common neighbour; paths of length two; fourth moments around a middle event | 7,560 | paths |
| `edge_commutator.py`, `rootwords.py` | the vectors P_B P_C f_i − P_C P_B f_i; moments ⟨g_i\|W\|g_i⟩; F ≤ 41/20 | 1,695 | words |
| `incidence.py`, `incidence_projection.py` | sums over neighbours as vectors, with their projections | 351 | incidence |

A typical proof is short. For example, the rows of `pair_charge.py` are averages of the Cauchy–Schwarz inequality |⟨2Eg_i|2Eg_j⟩|² ≤ ‖2Eg_i‖²‖2Eg_j‖² with fact 1. What needs care is
the bookkeeping: which pairs a sum runs over, and the weights 9, 10 and 10 − a of the partners.

Six further lines of the model programs (45 inequalities and 2 Gram blocks) are not proved. The verification programs refuse them, so no
certificate can use them.

## 5. The contradiction

For the averages x of a paradox let E_k(x) = 0 be the equations, I_k(x) ≥ 0 the inequalities and G_b(x) ⪰ 0 the Gram blocks. For integers y_k, integers
q_k ≥ 0 and integer matrices L_b

    0 ≤ Σ y_k E_k(x) + Σ q_k I_k(x) + Σ_b tr(L_bᵀ G_b(x) L_b) = c + Σ_{j≠0} v_j x_j,

where c and the v_j are integers. The certificates give y, q, L with c < 0 and Σ_{j≠0} v_j x_j < |c|, a contradiction. The two programs bound this remainder in
different ways:

* **`verify.py`** first finds variables that must vanish (a sum of nonnegative terms that is at most 0, a Gram entry next to a zero diagonal), then bounds all
  other variables from the conditions themselves by interval arithmetic with outward rounding.
* **`second/verify2.py`** uses only the conditions with a multiplier. It bounds each variable from its definition: p ≤ 1/9, |⟨u|v⟩| ≤ ‖u‖‖v‖, and types that are impossible by a lemma proved by hand
  (checker, Lemma 1). It shares no code with the first program except the one that writes the rows.

| | no single neighbour | some single neighbour |
|---|---|---|
| equations / inequalities / Gram blocks with a multiplier | 9,678 / 48,859 / 7,307 | 16,630 / 91,571 / 13,068 |
| remainder divided by \|c\|, first program | ≤ 0.764607 | ≤ 0.297501 |
| remainder divided by \|c\|, second program | ≤ 0.053471 | ≤ 0.510603 |

All numbers in both programs are integers or fractions. Section 1 of [checker](14-ten-ten-ten/checker.md) proves that whatever the first program accepts is a proof; section 2 does this for the second program. ∎

## 6. Reproduction

```sh
cd search/ten_ten_ten
python3 verify.py noleaf          # ends with "no solution"; about 2 minutes, 1.6 GB of memory
python3 verify.py leaf            # ends with "no solution"; about 3 minutes, 1.7 GB
python3 second/rows.py            # writes the rows of the model for the second program; 1 minute, 1.1 GB
python3 second/verify2.py         # ends with "all confirmed"; 1 minute
python3 elem.py caps              # table of fact 5
for f in matrices three captable hall_mid dim spectral_exact; do python3 facts/$f.py; done    # exact calculations of the appendices "facts" and "incidence"
```

`verify.py` needs only Python 3, the programs in `second/` also NumPy, those in `facts/` also SymPy. The logs in the
same directory are from a run in a fresh clone of the repository.

## 7. What was checked, and what was not

* **Statements and programs.** Every program line was proved again from the definitions by a reader who had not written it. The statements were compared with the rows of the programs, coefficient by
  coefficient or numerically on hundreds of graphs with formal vectors, where the equations must hold and every inequality and Gram block must equal its explicit sum of nonnegative terms
  (last sections of the appendices). Two further readers tried to refute the statements and found nothing.
* **True paradoxes.** The inequalities behind the conditions, as far as they do not count ten events, were evaluated on H33, on its blow-ups and splits and on certified larger examples. All hold.
* **Certificates.** 99 altered certificates and 6,000 random small models with a known solution gave no false acceptance.
* **Second audit.** The branch `research/ghz31-32` (`search/audit30/`, commit `1a039a9`) contains an audit by another author, with its own proofs of the facts and the conditions, its own reconstruction of all
  rows and its own arithmetic. It reaches the same conclusion. Its programs were run again here (`search/minimality_work/round10/elementary/review/replay_astra/`).
* **Not done.** The proofs, the programs and all these checks were made by AI systems. No person has refereed them yet, and nothing is formalised in a proof assistant.

The scripts and logs of the review are in `search/minimality_work/round10/elementary/review/`.

## 8. Remarks

* **Origin.** The averaged model was developed on the branch `research/ghz-pair-reflection` for dimension 19 (`search/degree30`, commit `7f81bfb`; the modules in `search/ten_ten_ten/model/` are unchanged copies). The version
  used here keeps only conditions with short proofs and assumes no dimension. The names `d19.py` and `variance19.py` are historical.
* **Room.** The remainder is well below |c| in both programs. F ≤ 41/20 could be replaced by F ≤ 41/20 + 10⁻⁴ (words, section 3); the largest value found numerically is 2.04904. All of fact 6 is used, through the list of
  types: without s = 3 and 7, for example, there are 3,637 types instead of 3,234, and the certificates do not cover the additional ones.
* **Other sizes.** The proof uses the number ten everywhere: in the facts, in the weights of the averages, and in the identity Σ(1 − 9p_i) = 1 over a context. For a context of eleven events this sum is 2, fact 6 fails in
  general, and the conditions become weaker. So (10,10,11), (10,10,12) and (10,11,11) need a separate argument. By Corollary 3.64 excluding (10,10,11) would give n_min ≥ 32, and excluding both (10,10,12) and (10,11,11) would
  give n_min = 33.
* **A consequence for (10,10,11).** Fact 2 holds there too: merging two events without a path would give contexts (10,10,10), excluded by Theorem 1.16, or (9,10,11), excluded by Theorem 1.2.

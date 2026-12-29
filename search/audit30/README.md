# Independent audit of the two ten-event GHZ certificates

**Verdict.** I find the exclusion of $(10,10,10)$ sound for real and complex event vectors in any dimension. Every permitted row has a derivation and matches the reconstructed coefficients. Both integer certificates give strict contradictions. The leaf build checks 27,630 equations, 147,730 inequalities and 20,186 Gram matrices covering 4,801,174 entries. The no-leaf build omits one inequality. The [issues and small examples](#issues-and-small-examples) below affect the description or the safety of the checking procedure. None invalidates the pinned proof.

For the three-context GHZ problem this raises the minimum event count to **at least 31** and establishes **minimum dimension 20** when combined with the existing projection argument and H33. It leaves $(10,10,11)$, $(10,10,12)$ and $(10,11,11)$ open below 33. See [the dimension argument](#why-this-settles-dimension) for the dependencies. All numbering refers to the audited revision. This branch is a review, and leaves both input branches untouched.

## What was audited

* [The input list](https://github.com/ManekiMeow/threecontext/blob/fead2246ba3df19a50d32b49069a981c6b6677e8/search/minimality_work/round10/elementary/conditions.txt), `elem.py`, `filt.py`, `checkE.py`, `verify.py`, the parent `refine.py` and both certificate files from [fead224](https://github.com/ManekiMeow/threecontext/tree/fead2246ba3df19a50d32b49069a981c6b6677e8/search/minimality_work/round10/elementary).
* The model dependencies in [search/degree30 at 7f81bfb](https://github.com/ManekiMeow/threecontext/tree/7f81bfb6664f49e3a8019bb6df8c50380dfc871d/search/degree30). [pins.py](pins.py) verifies both Git tree IDs and uses temporary copies. Changes to a working tree or a moving branch cannot substitute different model files.
* The flag is `dim=False` throughout. The names `d19.py` and `variance19.py` do not impose a dimension in this run.

### Proof map

| Input or family | Reasoning and tests |
|---|---|
| A and B1–7 | [Positive support, contraction, paths, leaves, degree caps and strict expansion](input/inputs.md). [Exact checks](input/audit_inputs.py) include 60 positive rational pivots across the original path and three Hall matrices, symbolic Gram residuals, positive H33 and split controls, and all 25 unordered degree pairs including $(1,1)$ before exclusion. |
| B8 | [Independent proof of both spectral upper bounds](SPECTRUM.md). [Exact scalar and trace checks](identities.py). |
| Pair types, `elem`, `filt`, `refine` | [Derivation including an elementary proof of the 25 extra leaf deletions](MIDDLE.md). [Venn-cell generation](pair_types.py) and [optional check against the original filters](compare_original.py). |
| `model`, `projections`, `twice`, `marginals`, `fan`, `d19`, `variance19`, `coupled` | [Vector lists, slacks and multiplicities](base/README.md), [coefficient reconstruction](base/rebuild.py) and [sector checks](base/sectors.py). |
| `elem`, `swapped`, `swapped_twice`, `pathcov`, `wedges`, `fastcancel` | [Vector lists and sums of squares](MIDDLE.md), [reconstruction](middle.py) and [polynomial checks including complex cancellation](identities.py). |
| `curvature`, `adjacent_mass`, `edge_commutator`, `rootwords`, `incidence`, `incidence_projection`, `pair_charge`, `pencil` | [Operator and vector derivations](high/proof.md), [reconstruction](high/check_high.py) and [noncommutative operator checks](high/operator_checks.py). |
| Both certificate files | [Independent integer verifier](arithmetic.py), [soundness and results](INTEGER.md), [full replay output](replay.txt). |

### Independence and limitations

We started from the list of conditions. The [local](input/blind.md), [base](base/blind.md) and [higher](high/blind.md) first derivations record the initial attempts, including incomplete steps. We examined the five requested files before checking the detailed dependent formulas. The list alone does not determine the columns, bucket partitions, normalizations or order of rows. The complete comparison used those conventions from the code. In particular the strict Hall proof was finished using the existing notes and their small matrices, with a separate exact implementation of the projection relations and factorization checks. The ordered-path bound also has two separate proofs here.

The replay uses the pinned **encoder** to identify the certificate indices. It imports none of the original filter, zero propagation, interval or certificate routines. With `--rebuild` it independently constructs every allowed family and compares against those indexed rows. Base moments and all oriented pair matrices are checked first. The later families use those verified pair entries and the coordinate dictionary. Equations deduplicated jointly by `model` and `projections` are compared as primitive integer relations up to sign. Other comparisons use exact integer coefficients, including both halves of each matrix. For the two cases we also ran the generators separately. This is a mathematical audit with executable exact checks. It is not a proof-assistant formalization or a source-blind reconstruction of an unspecified serialization.

## Reproduction

From the repository root with both Git objects available. We used CPython 3.12.14 with assertions enabled. Start from a clean Python path because the encoder imports several modules by bare name. No optimizer or third-party package is needed for the following commands.

```sh
git fetch origin ccr-62e9397c-pec1tr research/ghz-pair-reflection
unset PYTHONPATH PYTHONOPTIMIZE
a=search/audit30
python3 -B -S "$a/input/audit_inputs.py" .
python3 -B -S "$a/base/sectors.py"
python3 -B -S "$a/high/operator_checks.py"
python3 -B -S "$a/identities.py"
python3 -B -S "$a/replay.py" --rebuild
python3 -B -S "$a/compare_original.py"
```

The default both-case run generates the leaf model once, then removes its last elementary row. To check the second build separately run `python3 -B -S search/audit30/replay.py --rebuild noleaf`. Omitting `--rebuild` rechecks the certificates without repeating the coefficient audit. [compare_original.py](compare_original.py) is a separate differential and negative-control test. It alone imports the original checking code. An optional NumPy test, `python3 -B search/audit30/base/blind.py`, checks four formal Hermitian examples on exactly thirty labels with Gaussian integer arithmetic modulo 65519. These formal examples test algebraic identities only.

## Issues and small examples

**1. The original verifier requires assertions.** In [the negative control](compare_original.py) the model consists of one fixed variable $x_0=1$, one valid inequality $x_0\ge0$, and no matrices. An illegal multiplier $-1$ gives a spurious bound $-2^{44}<0$ under `python -O` because the sign check in `checkE.py` disappears. The normal interpreter rejects it. The original final decision in `verify.py` also uses an assertion. Guard the entry point against optimized execution or use explicit exceptions. The new replay refuses optimization and checks weights explicitly.

**2. The cap test is incomplete.** `elem.py caps` samples a grid. Its `or a==1` makes every leaf test print true regardless of the advertised cap. Change just the proposed $(1,9)$ bound on $10p$ to $1/4$. The grid point $(1/18,8/9,1/18)$ already gives $80/297>1/4$ in the reciprocal relaxation, but the decision still prints true. This is a test of the helper, not a purported GHZ instance. Exact optimization plus B4 confirms the actual table, including $80/297$.

**3. The wording of the inputs needs a few corrections.**

* A needs the lower bound of 30 before the exclusion. Saying that 30 is the smallest possible number can suggest attainment. Choose phases with $g_i^*\psi=\sqrt{p_i}$ before using $f_i=\sqrt{p_i}g_i$. A single vector with negative state overlap already shows why the phase convention matters. Maximality allows adding only cross-context edges.
* B8 must count ordered **cross-context** pairs. Including self-pairs contributes 30 from the diagonal alone, exceeding $81/4$. The actual row uses the cross sum.
* The C entry for `adjacent_mass.py` gives the interval for $9\sum_{j\in N}p_j$. The total deficit $\sum_{j\in N}(1-9p_j)$ lies in $[0,1]$. At degree two and uniform probabilities $1/10$ the deficit is $1/5$, outside $[1,2]$, while the scaled mass is $9/5$. This local example uses just the ten-event probability constraints. The encoded signs are correct.
* The unweighted words in `rootwords.py` act on $g_i$. The empty word has squared norm one, whereas $f_i$ at probability $1/10$ has squared norm $1/10$. The weighted identifications use $f_i$.
* The statement that all of `coupled.py` lines 158–163 are refused needs an exception. Line 159 appends two inequalities. Both certificates **use** the $Q$ row and omit the $D$ row. [The integer audit](INTEGER.md) verifies the distinction by coefficients.

**4. Limits of the reported controls.** Section D refers to historical runs. The formal Hermitian tests have no positivity guarantee. The positive tests change context sizes and caps and skip some rows, including zero data. They cannot exercise all ten-event conditions. We checked the control sources and item 13 of the results file, ran both original exact verifiers and [17 pinned exact controls](INTEGER.md), and replaced the numerical evidence for B8 with a proof. We did not reproduce the historical random trials, optimizer maxima or the reported number of runs. None is needed for either contradiction.

**5. Errors caught during this audit.** In an initial derivation the ordered-path cross matrix needed symmetrization. Its $(1,2)$ and $(2,1)$ entries involve different projections, so only their average can be substituted in a symmetric quadratic form. The exact test keeps them separate. In my first coefficient reconstruction I used one partner average in place of its sum at `elem.py` line 93. Even one distant partner of weight $t_j$ contributes $t_j/9$ to the average and $t_j$ to the sum. Multiplying by nine resolved all 42 differences. A first total of matrix entries included the 8,101 scalar rows of the higher families as well. The [final count](INTEGER.md) is taken directly from the matrix dimensions. These were errors in the audit drafts.

## Why this settles dimension

The [basic argument](input/inputs.md) gives at least nine positive events per context. Nine in one forces at least twelve in each other context. Below 33 each size is therefore at least ten, so thirty requires exactly the excluded triple.

For clarity, the following is a check of the [earlier projection argument, Corollary 1.5 and Theorem 1.6](https://github.com/ManekiMeow/threecontext/blob/fead2246ba3df19a50d32b49069a981c6b6677e8/exclusions/02-projection-bound.md). On the state complement the three projections have rank sum $n-3$, real triple trace $-1$ and ambient dimension $D=d-1$. For any three projections $A,B,C$ there,
$$
8\operatorname{Re}\operatorname{tr}(ABC)\ge\operatorname{rank}A+\operatorname{rank}B+\operatorname{rank}C-2D .
$$
Indeed minimize $\operatorname{tr}A(4BC+4CB-I)$ on each two-projection block of $B,C$. On a scalar block the minimum is $\min(0,8bc-1)\ge b+c-2$. On a two-dimensional block with overlap $s\in(0,1)$ the two eigenvalues are $4s^2\pm4s-1$. Their negative part sums to at least $-2$, with equality only at $s=1/2$. This gives $n\le2d-7$. Equality requires trine planes with three rank-one projections, and lines supporting exactly two projections. The minimizer is fixed on each equality block since none of these eigenvalues is zero.

In dimension 19, after the audit only $n=31$ could remain, forcing equality. The triple trace requires eight trine planes. The two remaining lines must be shared between different pairs to avoid a nine-event context. The two ten-event contexts $B,C$ then share no such line. Restoring the state, $F=(3I+3\psi\psi^*+P)/2$, where $P$ projects onto the two lines. Its matrix element between $b\in B,c\in C$ on an edge is twice their overlap by triangle freedom, hence $g_b^*g_c=3\sqrt{p_b p_c}$. Every neighborhood across this pair has probability $1/3$. It consists of three saturated events or four containing every deficient event, by the deficit sum. Consequently all deficient $C$ columns in the overlap matrix are proportional. That matrix has rank nine from the state and eight trine planes. There are exactly two deficient columns since one alone would have probability zero. The same holds in $B$.

Choose distinct saturated $b,b'$ in $B$. The identity $\|(2F-3I-3\psi\psi^*)g_b\|^2=1-9p_b=0$ gives $Pg_b=0$ and likewise for $b'$. On the trine planes the compression of the $C$ projection to $B$ is one quarter of the identity. Thus $g_b^*P_Cg_{b'}=1/12$. The edge formula instead makes it the probability of their common $C$ neighbors. This is a multiple of $1/9$ because the two deficient columns occur together and have combined probability $1/9$. This excludes 31 events in dimension 19. The rank-20 H33 Gram matrix checked in [audit_inputs.py](input/audit_inputs.py) attains 20.

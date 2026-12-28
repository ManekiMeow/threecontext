# Independent review: is there really no paradox with three contexts of ten events?

You are an independent referee. A computer-assisted argument claims a theorem. Try to break your part of it. Work as if an error is hidden in it:
an error is worth more than ten confirmations. Statements in comments, documents, logs or file names that something is "checked", "proved" or
"exact" are claims of the authors, not evidence.

## Claim

There is no realization of a three-context GHZ paradox with three contexts of ten events, in any dimension, over the reals or the complex numbers.
(Consequence: every three-context GHZ paradox has at least 31 events, and the smallest dimension is 20.)

Setting. psi is a unit vector. A, B, C are three orthonormal sets of ten vectors g_i ("events"), psi lies in the span of each of them,
p_i = |<g_i|psi>|^2 > 0, f_i = g_i <g_i|psi>. So the f_i of a context sum to psi, <psi|f_i> = <f_i|f_i> = p_i. Pairs of non-orthogonal events of different
contexts are edges; the paradox means that there is no triangle. The graph is completed to a maximal triangle-free (tripartite) graph. "Adjacent",
"neighbour", "degree" refer to the completed graph: non-adjacent events are orthogonal, adjacent ones may be orthogonal too. P_A, P_B, P_C are the
projections onto the spans of the contexts, F = P_A + P_B + P_C, F psi = 3 psi. (In code F also names the matrix <f_i|f_j>.)

Method. x is a long vector of averages: over the six orders of the contexts, the ten events i of the first context and the partners j in the first or
second one. The file control/evalmodel.py defines every entry of x for given vectors; that file is the definition of the variables. The model is a list of
code lines that append rows: equations (E, form = 0), inequalities (I, form >= 0), Gram blocks (G, symmetric matrix of forms, positive semidefinite).
A stored integer certificate shows that no x satisfies all used rows. So the theorem holds if
 (1) for every genuine realization, x as defined in evalmodel.py satisfies every used row, and
 (2) the check of the certificate is sound.

## Places (read only)

- Model code of the first author: /tmp/claude-0/s/787916103361/scratchpad/astra2/search/degree30/*.py, notes: /tmp/claude-0/s/787916103361/scratchpad/astra2/exclusions/NN-*.md
- Code of the second author: /home/user/threecontext/search/minimality_work/round10/elementary/ (elem.py assembles the model, filt.py, checkE.py, verify.py,
  control/), and ../refine.py. conditions.txt there is the authors' map: facts used as input (section B) and conditions with their sources (section C).
- Statements 3.x and 1.x: /home/user/threecontext/exclusions/01-basic-bounds.md, 04-support-structure.md, 13-pair-reduction.md
- Test bench: /tmp/claude-0/s/787916103361/scratchpad/review/bench.py. Read its docstring first. It stores the complete model line by line with the
  parameters of every row and evaluates x on formal configurations. A quick example is trial.py in the same directory.

## What to do for each code line of your part

1. Derive the condition yourself, from the definitions, before you read the authors' derivation.
2. Find an explicit witness.
   - Equation: which identity it is, and which facts it uses (zeros of the graph, row sums, orthonormality, counting).
   - Gram block: explicit vectors, as functions of the configuration, and nonnegative weights such that the block is the weighted sum (average) of the real
     parts of their Gram matrices (or a principal part or a congruence of it).
   - Inequality: an expression that is a sum of manifestly nonnegative terms, or of terms that are nonnegative by one of the input facts in section B of
     conditions.txt. Name the fact and check the direction, the constant and that the fact applies to this case.
3. Confirm the witness as an identity with your own code. Compute it directly from cfg.F, cfg.p, cfg.adj, cfg.P on formal configurations (contexts of exactly
   ten events) and compare it with M.value(row, x) for every row of the line that is not trivially zero. Use at least 20 different graphs, among them at least
   5 with a leaf (config(seed, leaf=True)) and 5 stored ones (config(k, file='graphs2.txt')). A formal configuration has the right zeros, row sums and
   probabilities, but its Gram matrix is not positive. So identities must hold on it, while an inequality may fail: that is no error by itself.
   Do not use the authors' audit_*.py or control scripts as a substitute; you may read them.
4. Think separately about special cases that random graphs rarely meet: equal degree classes (factor 2, double counting of ordered and unordered pairs),
   exchanged contexts, events with a single neighbour, empty neighbourhoods or classes, pooled (clipped) degree classes, pairs without common neighbours.
   List which rows or shapes of your lines were never tested with a nonzero value and why you believe or doubt them.
5. If something is wrong, give the smallest concrete example: row, configuration, both values, and whether it would matter for a genuine realization.

An error in a comment or note that does not affect the row is a remark, not an error. A row that is weaker than it could be is fine.

## Rules

- Write only into your own directory /tmp/claude-0/s/787916103361/scratchpad/review/PART/ (PART = name of your part). Do not change, move or delete anything
  else. No git commands, no network, no messages to anyone.
- One thread (export OMP_NUM_THREADS=1), less than 1.2 GB of memory, every command shorter than 110 seconds (split longer work or run it in the background and
  poll it a few times). Other referees work on the same machine. Do not build the complete model (elem.problem on all classes): it is stored.
- No large searches. The point is derivations and identities.
- Do not start other agents.

## Deliverables

- PART/REPORT.md: for every code line of your part the exact statement, a proof short enough to be printed and complete enough to be checked by a reader who
  sees only the setting above and section B of conditions.txt, and how it was confirmed. Write formulas in plain text. This text will be used for the final write-up, so
  write proofs, not remarks about the code.
- PART/*.py: your scripts, runnable as they are.
- The structured answer: one entry per code line with verdict valid, invalid or unclear. "valid" requires a derivation of your own. Say "unclear" when you are not sure;
  do not round up.

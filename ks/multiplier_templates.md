# A strict dimension gap for symmetric allowed supports

**Theorem (computer-assisted).** Let $p$ be prime, $e\mid p-1$, and
$H$ a four-partite graph on four labelled copies of $\mathbb F_p$.
Suppose $H$ is $K_4$-free and invariant under simultaneous translations
and multiplication by nonzero $e$-th powers. With $G=\overline H$,

$$
  e\le5\quad\Longrightarrow\quad\xi_{\mathbb C}(G)\ge p+1 .
$$

At $e=6$ the same conclusion holds unless $H$ contains one of the
[remaining graphs](index6/README.md), up to a common rescaling and a
permutation of the parts. In particular all other primes are excluded.

The [orthogonal rank](orthogonal_rank.md) requires only the prescribed
zeros. An allowed overlap may vanish, and the actual nonzero entries can
break every symmetry of the allowed support. The earlier theorem for
[actual multiplier supports](multiplier_theorem.md) needs fewer tests.
The distinction matters because a unique common position of two rows
can disappear on passing to a subgraph.

## Why the enumeration covers arbitrary extra zeros

The four part cliques of $G$ give $\xi(G)\ge p$. Suppose equality
holds. Each part is a basis. Write $H_0\subseteq H$ for the graph of
actual nonzero overlaps. It is $K_4$-free. A repeated ray in different
parts is impossible. Indeed, expand a ray through a third basis, then
expand one of its nonzero overlaps through the fourth. This would give
a nonorthogonal transversal containing both copies.

Take the union $H_*$ of the images of $H_0$ under the affine group in
the statement. This union is still contained in $H$ and thus $K_4$-free.
It has at least nine neighbours per other part and at least 31 in total
at every vertex, by Lemma 5.9 and Corollary 1.18 of [RESULTS](../RESULTS.md)
applied before taking the union. **Every edge of $H_*$ has a two-step
path through each other part.** Expand its preimage's inner product
in that basis and use one nonzero term, then apply the same permutation.

Thus $H_*$ has the class masks and prime bounds of the earlier
enumerations. We retain the degree, $K_4$, and two-step path tests.
We drop both tests that use a unique position. In particular an
orthogonal pair may have exactly one common position in $H_*$.
No assumption that $H_*$ itself has an exact realization was used.

## Checking all remaining graphs

| Index | Masks passing the weaker tests | Rows of the previous enumeration | Further local tests | Further fourth-order tests | Subgraphs |
|---|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 0 | 0 | 0 |
| 3 | 15 | 15 | 0 | 0 | 0 |
| 4 | 154 | 151 | 3 | 0 | 0 |
| 5 | 718 | 692 | 26 | 0 | 0 |
| 6 | 54,226 | 6,770 | 4,009 | 2 | 43,445 |
| **Total** | **55,113** | **7,628** | **4,038** | **2** | **43,445** |

Index one is immediate as in the earlier theorem. The 858 previously
enumerated rows at indices through five all have strict rank gaps.
Their local matrices and shared moments apply to subgraphs as well.
At index six, the [separate proof](index6/README.md) also handles
the 21 zero-offset cases allowing extra zeros. Its remaining open
cases have a single nonzero class on each edge. All 4,038 further
local tests use the same positive-definite certificates as before.
The two additional fourth-order tests are at $p=127$.

Finally each of the 43,445 other rows embeds in a graph already
excluded. The [checker](multiplier_templates.py) permutes the four
parts and rotates all six masks by a common class shift, correcting
reversed edges by $-1$. For each of the six positions it makes a bit
set of the certified graphs at that prime and index containing the
required mask. A nonempty intersection identifies a single supergraph
satisfying all six inclusions. Only patterns with a multibit mask are
used as supergraphs, so none of the open cases enters the proof.
A representation for the smaller allowed graph would also give one for
the larger. This proves the claimed strict dimension bound. ∎

## Reproduction

First verify the [indices through five](multiplier_theorem.md) and
[index six](index6/README.md) calculations. Then run the following
from the repository root with GNU C++17 and Python, with assertions
enabled.

```sh
out=$(mktemp -d)
g++ -O3 -std=c++17 ks/multiplier_audit/enumerate6.cpp -o "$out/list"
"$out/list" --templates > "$out/all.txt"
g++ -O3 -std=c++17 ks/multiplier_audit/localcheck.cpp -o "$out/check"
xz -dc ks/index6/template_local.txt.xz | "$out/check" "$out/all.txt" > "$out/left.txt"
python ks/multiplier_templates.py "$out/all.txt" "$out/left.txt"
```

Omit the second filename to repeat the local tests in Python.
A second enumeration gave the same 54,226 rows at index six.

```sh
g++ -O3 -std=c++17 ks/multiplier_audit/alternative6.cpp -o "$out/alt"
"$out/alt" --templates > "$out/second.txt"
grep '^6 ' "$out/all.txt" | cmp - "$out/second.txt"
```

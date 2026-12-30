# No four-cover KS graph in the multiplier families of index at most five

**Theorem (computer-assisted).** Let $p$ be prime and let $e\mid p-1$ with
$1\le e\le5$. Give the four orthonormal bases in $\mathbb C^p$ labels
$(i,x)$ with $x\in\mathbb F_p$. Suppose that the **actual** nonorthogonality
graph is invariant under the simultaneous maps $x\mapsto ax+b$, with $a$
a nonzero $e$-th power and $b$ arbitrary. Then their union is KS-colourable.

The affine permutations need only preserve the graph. They need not be
implemented by unitaries. This includes graphs with zero offset allowed
between some pairs of bases, and arbitrary unions of multiplier classes.
The proof does not cover arbitrary four bases. A [stronger rank theorem](multiplier_templates.md)
also handles $K_4$-free allowed supports when extra zeros break symmetry.
The [index-six calculation](index6/README.md) reduces the next index to a finite list.

## Reduction to a finite calculation

By [§5.2](../RESULTS.md#52-which-rays-and-internal-bases-matter), a KS
example would have four disjoint covers. A $K_4$ in the nonorthogonality
graph would give a colouring. Indeed, translate the four labels uniformly.
The probability of selecting any particular vertex is $1/p$, and any
contained basis is hit at most once. Its expected number of hits is one,
so it is always hit. A KS example must therefore be on Route A.

By Corollary 1.18, $p\ge20$, hence $p\ge23$, and every vertex has at
least 31 neighbours. Lemma 5.9 gives at least nine neighbours in each
other part. At index one every pair of parts therefore allows every
nonzero offset, so four distinct coordinates give a $K_4$. For larger
indices, Proposition 5.16 gives

$$
p-3e^2\le(e-1)^2(2e+1)\sqrt p .
$$

Indeed each offset set contains a whole nonzero class. Above the bound
one can successively choose vertices in prescribed difference classes
from all earlier vertices by Lemma 5.14. The enumerator uses integer
squaring on the positive branch to stop the prime scan. The cutoffs for
indices two through five are 46, 838, 6657 and 31126.

## Exact support enumeration

[multiplier_enumerate.cpp](multiplier_enumerate.cpp) uses the least
primitive root $g$. A mask has bits $0,\ldots,e-1$ for the classes
$g^j K$, with $K$ the $e$-th powers, and bit $e$ for the zero offset.
Reversing a part pair shifts its nonzero classes by $(p-1)/2$ modulo $e$.
The six masks are output in order 01, 02, 03, 12, 13, 23.

* First consider one nonzero class per pair. Translation and scaling
  normalize the first two coordinates to $0,1$, rotating the other
  classes by the same shift. Group each possible third or fourth
  coordinate $y$ by the two classes of $y,y-1$. For every two such
  groups tabulate all possible classes of $z-y$. If all nonzero
  choices occur, every union pattern contains a $K_4$. No prime
  above 1000 needs further processing. The program stops with an
  error if a prime above that implementation threshold needs it.
* For other primes enumerate all masks of size at least nine. Reject
  a mask if it meets some distinct translate in exactly one element.
  Two different rows of a unitary cannot have only one common
  nonzero column.
* For each triple of parts, fix two endpoints and expand their inner
  product in the remaining basis. If the number of common neighbours
  is zero, the endpoint pair must be forbidden. If the number is one,
  it must be present. These tests are made for every endpoint class,
  including zero, and each of the three middle parts. They use the
  actual support assumption. A pair merely allowed to be nonorthogonal
  in an arbitrary larger graph need not pass the one-path implication.
* Use a smallest mask by cardinality for 01 and rotate it to its least
  code. Choose the compatible triples on 012 and 013 independently.
  Compute the excluded 23 offsets by taking the union of the $K_4$
  table entries, undoing the normalization for every allowed nonzero
  01 class. When 01 allows zero, also exclude differences between
  points of $S_{02}\cap S_{12}$ and $S_{03}\cap S_{13}$. Try every
  remaining 23 mask compatible with the triples 023 and 123. Check
  total degree at all four parts. Deduplicate under permutations of
  parts and common class rotation.

No floating-point comparison or SAT verdict is used in this scan.
The input lower bound on 31 events is the computer-assisted result in §1.

## Certificates for every remaining graph

| Index | Enumerated | Strict local bound | Shared projector moments |
|---|---:|---:|---:|
| 2 | 0 | 0 | 0 |
| 3 | 15 | 15 | 0 |
| 4 | 151 | 141 | 10 |
| 5 | 692 | 673 | 19 |
| **Total** | **858** | **829** | **29** |

For a strict local bound choose a root $w$ in one part. The certificate
gives a real positive semidefinite matrix $W$ indexed by the neighbours
of $w$. Its diagonal is $D$ and its entries on every allowed edge are
$-M$, where $2M>D$. Let $u_x$ be Gram vectors for $W$ and $P_x$ the
ray projectors. For each of the three other parts the sum of $P_x w$
over its neighbours is $w$. Nonedges give zero cross terms. Thus

$$
0\le \left\|\sum_x u_x\otimes P_x w\right\|^2
= 3D-6M < 0 .
$$

The [integer data](multiplier_local.txt) store the nine integers of
the support row, then the part of $w$, $D$, $-M$, and one integer
for each free orbit of unordered pairs under the multiplier subgroup.
The root coordinate is zero. The checker constructs an integer lower
triangular $L$ and proves $10^{22}W-LL^T$ has positive diagonal and is
strictly diagonally dominant. Every entry is checked by integer
arithmetic. The matrix need not be a numerical optimum.

For the other 29 graphs see the [shared moment proofs](multiplier_moments.md).
They use sums of squared norms and integer positivity tests. The verifier
decodes the saved graph files and the nine union graphs as actual offset
sets, recomputes their canonical masks, and removes exactly one
corresponding row for each proof. It fails on missing, duplicate or
unaccounted rows. Thus the earlier numerical theta census is not a
premise. ∎

## Reproduce from the repository root

```sh
c++ -O3 -std=c++17 ks/multiplier_enumerate.cpp -o /tmp/multiplier_enumerate
/tmp/multiplier_enumerate > /tmp/multiplier_census.txt
cmp /tmp/multiplier_census.txt ks/multiplier_census.txt
python ks/multiplier_census.py /tmp/multiplier_census.txt
```

The Python verifier is standard-library only. Use assertions enabled.
Without a filename it checks the saved list. To search again for the
local integer matrices use `python ks/multiplier_local_search.py /tmp/new-local.txt`
with NumPy. The search uses alternating reflections and the verifier
checks the rounded result. Rounding can vary across platforms.

A second enumerator used additive counts and canonical masks to recover
the same list. Its separate local checker uses a different Cholesky
factor and checks the residual with 128-bit integer arithmetic. These
optional cross-checks use GNU C++17 with assertions enabled.

```sh
g++ -O3 -std=c++17 ks/multiplier_audit/mulcheck.cpp -o /tmp/mulcheck
g++ -O3 -std=c++17 ks/multiplier_audit/localcheck.cpp -o /tmp/localcheck
/tmp/mulcheck > /tmp/second-list.txt
cmp /tmp/second-list.txt ks/multiplier_census.txt
/tmp/localcheck /tmp/second-list.txt < ks/multiplier_local.txt > /tmp/remaining.txt
wc -l /tmp/remaining.txt
```

The last file has the 29 rows requiring the stronger tests.

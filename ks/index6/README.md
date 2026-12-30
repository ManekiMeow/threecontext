# The index-six multiplier family

**Computer-assisted reduction.** Write $K$ for the sixth powers modulo
a prime $p\equiv1\pmod 6$, and $g$ for the least primitive root.
Suppose the **actual** nonorthogonality graph of four covering bases
is invariant under simultaneous translations and multiplication by
elements of $K$. Up to permuting the bases and multiplying all
coordinates by a common nonzero scalar, any KS example in this family
has one of the following forms.

| Allowed nonzero difference sets on 01, 02, 03, 12, 13, 23 | Remaining primes |
|---|---|
| $K,g^2K,g^4K,g^4K,g^2K,K$ | 1033, 1297 |
| $K,K,K,K,K,K$ | 2089, 2281, 2341, 3457 |

No zero offsets occur in this list. Each of the six sets is a **single**
class. The surviving graphs are open cases. No realization is asserted.

For the common-set pattern at $p=1801,1933$ and the four larger primes,
[exact rational witnesses](../multiplier_fourth_witness.md) pass the
aggregate fourth-order tests. At the first two primes the fifth-order
test gives a contradiction on the same aggregated projections. This
demonstrates a strict improvement over those particular tests.

## Enumeration and proof counts

Use the [reduction for indices through five](../multiplier_theorem.md),
including the translation argument, which forces the graph to be
$K_4$-free. At index six the bound is $p-108\le325\sqrt p$, hence
$p<105841$. By the same local tests we may assume each part pair has
degree at least nine and each total degree is at least 31.

The [enumerator](../multiplier_audit/enumerate6.cpp) includes every
union of classes and allows the separate offset zero. For a fixed
primitive root the class $g^i K$ has bit $i$, and zero has bit six.
Rows give the index, prime, primitive root and six masks in the order
above. The least numerical tuple over all permutations and common
rotations is retained. The first mask may thus be taken minimal over
the six edges and all cyclic shifts, and the second at most the third.
Reversing an edge shifts its nonzero classes by $(p-1)/2$.

For coordinates $(0,x,y,z)$ multiplication by $K$ fixes $x$ at a chosen
representative of its class, including zero. For every choice of classes
on the first five edges tabulate the possible classes of $z-y$.
The union of these forbidden classes over the choices allowed by five
masks must be disjoint from the sixth mask. The transposed table in
the code first discards a fifth mask if no nonzero class could survive
on the sixth edge. A faster preliminary test takes $x=1$ after global
rescaling. If every nonzero assignment of the other five classes then
contains a $K_4$, every allowed union does too. As at lower indices,
a unique common column of two distinct rows is forbidden. When expanding
a cross overlap through a third basis, zero paths force a zero entry
and exactly one path forces a nonzero entry.

Two enumerators agreed on all [6,770 rows](census.txt). The proof
accounts for the rows in disjoint groups.

| Test | Exclusions |
|---|---:|
| [Neighbourhood Gram certificates](../multiplier_theorem.md) | 6,590 |
| Isolated triangles at $p=277$ | 21 |
| [Shared three-projector products](../multiplier_moments.md) | 34 |
| [Four-projector products](../multiplier_moments.md), 61 logged and 48 additional patterns | 109 |
| Extended fourth-order test, including one subgraph | 6 |
| Weighted aggregated test at $p=1153$ | 1 |
| [Fifth-order test](../multiplier_fifth.md) at $p=1801,1933$ | 2 |
| [Fifth order on the Klein four group](../multiplier_fifth.md#fifth-order-on-the-klein-four-group) at $p=601$ | 1 |
| **Still open** | **6** |

**The 21 zero-offset cases even with extra zeros.** In each such
row let $a=(i,0)$ for $i=0,1$, $b=(2,0)$ and $c=(3,0)$.
The only possible intermediate vertex expanding $ab$ through part 3
is $c$, and the only one expanding $ac$ through part 2 is $b$.
Thus the overlap moduli satisfy $s_{ab}=s_{ac}s_{bc}$ and
$s_{ac}=s_{ab}s_{bc}$. By Lemma 5.9, $s_{bc}\le1/3$, so both
$s_{ab}$ and $s_{ac}$ vanish. The same holds at every translate.
Delete these zero offsets, then intersect each remaining $S_{ij}$
with $S_{ik}+S_{kj}$ for every third part $k$. A path through each
other basis is necessary for a nonzero inner product. Fifteen rows
lose an entire part pair. The other six reduce to graphs already
covered by the local Gram certificates, after relabelling.

Thus every individual exclusion in this table proves a strict
orthogonal-rank gap even allowing additional zeros. The earlier
enumeration uses the actual support assumption for the unique-path
and unique-common-column tests.

The other 159 rows comprise the 76 single-class and 35 union patterns
from the older logs, and [48 additional rows](additional.txt).
The earlier numerical tests are unnecessary for completeness. The
verifier computes the canonical signature of every graph used in
the moment calculations and compares the sets with the census.

## Additional fourth-order equations

Use $t$ and $P_x$ from [the moment proof](../multiplier_moments.md).
The [extended verifier](../multiplier_extended.py) uses the same
positive Gram blocks with endpoints in different parts, then adds
the corresponding blocks for distinct $x,z$ in the same part. Here the
sum of $P_z P_b P_x$ over each intermediate basis is zero, so the
corresponding row sums vanish. For coincident endpoints $x=z$ form
two matrices indexed by neighbours of $x$,

$$
 T_{bc}=t(xbc),\qquad V_{bc}=t(xbxc),
$$

where adjacent repeats are collapsed. Both $V$ and $T-V$ are positive
semidefinite, as the real Gram matrices of $P_xP_bP_x$ and
$(I-P_x)P_bP_x$ respectively. Each part of a row of $V$ sums to
$t(xb)$, and $\sum_{z\text{ in the part of }x}t(xbzb)=t(xb)$.
For rank-one projections, before averaging, the $V$ entry is the
product of the two squared overlaps at $x$ times the common
normalization. Thus $0\le9V_{bc}\le t(xb)$ by Lemma 5.9. The verifier
checks the absence of a $K_4$ for each use of this inequality.

When the endpoint coordinates agree, simultaneous multiplication by
$K$ gives circulant blocks. Test vectors are expanded by the integer
recurrences in the verifier. Their quadratic forms use integer circular
correlations. The code multiplies polynomials evaluated at a power of
two exceeding twice the worst possible coefficient, decodes signed
digits, then folds modulo $X^{|K|}-1$. The sum of the tests minus a
linear combination of equalities and a nonnegative combination of
nonpositive inequalities must be nonnegative. It has a negative
constant whose magnitude exceeds the sum of absolute values of all
remaining coefficients. Since the variables have modulus at most one,
this is impossible. The offset sets of e6u32 at $p=601$ are contained
in those of e6u31, so the latter certificate handles both.

## Verification from the repository root

Use GNU C++17 and Python with NumPy. Keep assertions enabled.
The last step can take several minutes. Numerical searches are optional.

```sh
out=$(mktemp -d)
g++ -O3 -std=c++17 ks/multiplier_audit/enumerate6.cpp -o "$out/list"
"$out/list" 6 > "$out/six.txt"
cmp ks/index6/census.txt "$out/six.txt"
g++ -O3 -std=c++17 ks/multiplier_audit/localcheck.cpp -o "$out/check"
xz -dc ks/index6/local.txt.xz | "$out/check" "$out/six.txt" > "$out/left.txt"
OPENBLAS_NUM_THREADS=1 python ks/multiplier_index6.py "$out/left.txt"
```

With no argument the Python program performs the local integer tests
itself, more slowly. To run the second enumeration separately use

```sh
g++ -O3 -std=c++17 ks/multiplier_audit/alternative6.cpp -o "$out/alternative"
"$out/alternative" > "$out/second.txt"
cmp "$out/second.txt" ks/index6/census.txt
```

Both local verifiers check strict diagonal dominance of a scaled
integer matrix after subtracting an integer Gram matrix. The C++
version proposes a factor by floating-point Cholesky and checks
the residual with 128-bit integers. It uses scale $2^{35}$ for
the factor. The Python version uses integer square roots and a
different scale.

Search scripts include [local Fourier tests](../multiplier_orbit_local.py)
and [extended moments](../multiplier_extended_search.py). The weighted
test uses the [autocorrelation argument](../multiplier_moments.md)
with the [saved coefficients](../multiplier_weighted.json). The
[fifth-order notes](../multiplier_fifth.md) give the proof and a
method of finding suitable seeds.

# Integer proof and independent replay

Use [replay.py](replay.py) with [arithmetic.py](arithmetic.py), [pair_types.py](pair_types.py) and [the pinned encoder driver](audit_model.py). The [transcript](replay.txt) is from the full comparison and both certificate replays. The only place the original checking modules are imported is the optional [differential test](compare_original.py).

## Model coverage

All counts below refer to exactly ten events per context. The case with a leaf has a final inequality at `elem.py` line 110. The no-leaf case omits this row and zeros every frequency with a leaf endpoint. The two cases concern the **completed** graph and are exhaustive.

| Leaf build | Equations | Inequalities | Gram blocks | Matrix entries including both triangles |
|---|---:|---:|---:|---:|
| [Eight base families](base/README.md) | 26,502 | 125,486 | 11,666 | 4,015,121 |
| [Six middle families](MIDDLE.md) | 430 | 14,841 | 2,475 | 29,264 |
| [Eight higher families](high/proof.md) | 698 | 7,403 | 6,045 | 756,789 |
| **Permitted** | **27,630** | **147,730** | **20,186** | **4,801,174** |
| Excluded | 0 | 45 | 2 | |
| Generated | 27,630 | 147,775 | 20,188 | |

[coverage_check.py](coverage_check.py) checks that the 22 source groups partition the model and counts the matrix entries from their dimensions. The two model assembly overrides in `refine.py` are included with the matrices they change. The higher checker counts 764,890 scalar positions including its 8,101 scalar rows.

### Excluded conditions

The disabled rows are unavailable both to the multipliers and to zero and interval propagation. There are three unused `coupled.py` scalar conditions, 42 from `fastcancel.py` line 58 and two global matrices from `pencil.py` lines 19 and 21. No claim about their validity is needed.

At `coupled.py` line 159, the first inequality has coefficients $11,-256$ on the constant and stored $D$ coordinate. It is rejected. The second has $81,-128$ on the constant and the stored $Q$ coordinate. Since that coordinate stores $Q/32$, the row is $81-4Q$ as proved in [SPECTRUM.md](SPECTRUM.md). Its zero-based index is 135516. The two certificates give it positive weights of 2067084007379276777705001677 (leaf) and 9847350734194370014407127200 (no leaf). The arithmetic checker identifies it by the complete coefficient map. The base comparator separately recognizes the three excluded forms by coefficients.

## What the proof checks

Fix any realization and write $x$ for its 152,959 real coordinates. The constant $x_0$ is one. The independent program checks the labels, indices, sparse keys, multiplier signs, triangular shapes and integer entries. It sums over **columns** of each supplied lower triangular factor $L$, visiting both halves of each Gram matrix $G$. For the multipliers in the file it obtains the exact linear form
$$
W(x)=\sum_r a_r E_r(x)+\sum_s b_s H_s(x)
   +\sum_G\sum_j (L_G e_j)^T G(x)(L_G e_j).
$$
Here $E_r=0$, $H_s\ge0$, $b_s\ge0$ and $G\succeq0$. Hence $W\ge0$ in every realization. No rounding of $L$, tolerance on $W$, or approximate PSD factorization is used.

### Structural zeros and counting

A frequency is the expectation of an indicator, so it lies in $[0,1]$. Every variable whose first label is a raw profile represents an average supported on that event and vanishes if its frequency is zero. This applies to the profile-specific cell and projection variables. The additional `edge_comm` moments use only the endpoint degree classes and vanish if no admissible edge has those degrees. The program checks all ordered realizations of the degree labels before making that inference. It does not declare arbitrary aggregates zero based on one absent profile.

The allowed frequencies come from [the independent pair construction](MIDDLE.md). In the leaf case the counting part uses equations 24602, 24607, 24619, 26026 with weights $10,10,-81,90$ and inequalities 113881, 113913 with weights $81,810$. The resulting nonnegative expression is a sum of strictly negative multiples of 25 nonnegative frequencies only. Each must vanish. The [direct leaf proof](MIDDLE.md#a-direct-proof-of-the-additional-25-deletions) predicts the identical support independently.

The remaining vanishing steps are elementary consequences of the permitted rows. Record the sign of a single surviving term in an inequality, and either valid sign from an equality. In a nonnegative sum of nonpositive terms every term vanishes. For an equality one can use either orientation, and a single nonzero coefficient forces its variable to vanish. When a PSD diagonal vanishes, its entire row vanishes by the two-by-two principal minors. Repeat these steps until stable. No equation or sign inferred from the final separation is used to establish a bound.

### Bounding the leftover

[arithmetic.py](arithmetic.py) stores upper bounds on both $S x_j$ and $-S x_j$, with $S=10^{24}$. Initially only the constant, frequencies and structural or propagated zeros are bounded. For a row $\sum a_j x_j\ge0$, isolate a term $a_k x_k$. If the other scaled summands have total upper bound $R$, then
$$
-S\operatorname{sign}(a_k)x_k\le \left\lceil R/|a_k|\right\rceil .
$$
This remains valid for negative $R$. For an equality also reverse all signs. For an off-diagonal $g$ of a PSD matrix, upper bounds $A,B$ on the two scaled diagonal entries give $S|g|\le\lceil\sqrt{AB}\rceil$. Use integer square root with an extra unit only for nonsquares. Treat each of the two resulting inequalities as a linear row with that allowance added to $R$. A missing bound is infinite. A zero diagonal suffices even if the other bound is missing.

The original `checkE.py` uses lower and upper endpoints at scale $2^{44}$ and adds an extra unit after integer division, which is outward rounding. Its Gram bound uses integer square root plus one. It multiplies one triangle by the row dot products of $L$ with a factor of two off the diagonal. These are valid alternative implementations. The two procedures need not reach the same interval widths. Early stopping can lose a separation, but the result is accepted only with a strictly negative upper bound.

## Results

| Case | Kept pair orbits | Equation multipliers | Nonnegative multipliers | Gram factors | Variables forced zero |
|---|---:|---:|---:|---:|---:|
| No leaf | 1,646 | 9,678 | 48,859 | 7,307 | 100,512 |
| Leaf | 3,234 then 3,209 | 16,630 | 91,571 | 13,068 | 57,932 |

These are the main certificate counts, separate from the six counting rows. After three interval passes both signs of every variable had finite bounds in both cases. Summing the upper bounds with their coefficient signs gives the following exact contradictions.

```text
noleaf
coefficient of one = -9223109343727058174710262033
0 <= 10^24 W <= -1830115448565157428807577588297215388564647634918382 < 0

leaf
coefficient of one = -8588222078753947367015002585
0 <= 10^24 W <= -5855295604822778425261545577329681763817501927515850 < 0
```

As a fraction of the absolute constant the independent upper bounds are about $-0.198427$ and $-0.681782$, respectively. The original `verify.py` commands also passed, with ratios $-0.235393$ and $-0.702499$. These ratios describe a particular certificate and bounding procedure. They do not measure a physical noise threshold.

## Additional controls

In an isolated export of the pinned `search/degree30` directory I ran the following original exact checks with assertions enabled. All 17 returned success.

```bash
for module in h33 minimum coupled edge_commutator fan fastcancel frame incidence \
    incidence_build pair_charge pathcov pencil rootwords swapped swapped_twice twice wedges
do
    python3 -B -S "audit_${module}.py" || exit 1
done
```

These fixtures include H33, refinements and indefinite formal data. Their purpose is regression testing. They are not substitutes for the ten-event coefficient comparisons or positivity proofs.

Certificate SHA-256 digests of the compressed files at the audited revision

```text
70bead36b5a35ef1cbc7868d4cca0e23801411916db534346de28953cf93d6b1  cert_leaf.json.gz
71de5c3bf464aef148a6390a4ac5d9baea74ee850732ed5f93237162f7b14cc2  cert_noleaf.json.gz
```

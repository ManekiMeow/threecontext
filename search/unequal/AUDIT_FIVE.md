# Independent arithmetic for the degree-five tests

[Checker](audit_five.py) · [Controls](audit_five_control.py) · [Conditions and hypotheses](JOINT_INDEX.md) · [Directional cases](JOINT_FIVE.md)

The checker rebuilds the model with [joint_five.model](joint_five.py) and [joint_five_check.finish](joint_five_check.py). It then uses its own integer factor expansion, outward rounding and residual estimate. It needs Python 3.11 or later with assertions enabled and no external packages. Run from this directory.

```sh
python3 -B -S audit_five_control.py --paths
python3 -B -S audit_five.py 34 --localize --cycles --both --compare
python3 -B -S audit_five.py X --localize --both --compare
```

By default the checker requires a strictly negative **interval** bound, starting with only the constant fixed. It also accepts the production flag `--intervals` for this same test. The additional `--both` requires the estimate using the [absolute coordinate bound ten](JOINT_INDEX.md#coordinate-bounds-and-residuals) to succeed as well. The optional `--compare` calls the [original factor](../degree30/verify.py) and [interval](joint_intervals.py) routines after the independent calculation and compares every coefficient, both endpoints of every coordinate and the final bound.

For another certificate supply the exact case, optional `--file PATH`, each of `--localize`, `--cycles`, `--triples`, `--paths` used in building the model, and any restrictions `--X`, `--Y`, `--Z` or `--edges` with their integer values. The files encode multipliers. The model and hypotheses come from the command. A successful replay applies only to the specified test. This is an independent arithmetic check on shared constraints. It does not derive the constraints or prove that a collection of tests is exhaustive.

## Results

Both certificates passed both strict tests, including the comparison of every endpoint. The interval column gives the upper bound on the weighted sum **multiplied by** $D=2^{50}$. Neither interval calculation forced any individual coordinate to zero.

| Case | Coordinates | Gram blocks | Interval upper bound scaled by $D$ | Upper bound using ten, unscaled |
|---|---:|---:|---:|---:|
| [34](joint_five_34.json.gz) | 15,123 | 2,993 | $-91583497427105933189500177614878779453$ | $-6531850026072530339799$ |
| [X](joint_five_X.json.gz) | 22,398 | 4,314 | $-1213387417727309596080813518403552483934$ | $-991238862988960523444343$ |

Under the [degree 3–5 hypotheses](JOINT_FIVE.md) these two tests together force a five out of some ten. The arithmetic here covers the indicated files. It supplies no exclusion for arbitrary degrees.

## Why the arithmetic suffices

Let the coordinates be real $x_j$ with $x_0=1$. Expand the equality and inequality multipliers over the integer rows. Each equality contributes zero. Each inequality has nonnegative integer multiplier. For each Gram matrix $G(x)$ and integer lower triangular factor $L$ expand the columns separately, using all ordered pairs of indices within each column,

$$
\sum_k\sum_{i,j\ge k} L_{ik}G_{ij}(x)L_{jk}
=\sum_k (Le_k)^\top G(x)(Le_k)\ge0.
$$

This computes the coefficients $r_j$ of a form $\sum_j r_j x_j$ which must be nonnegative. The checker validates all input rows even for zero weights, checks block symmetry and exact lengths, and rejects duplicate object keys and noninteger multipliers.

For each sign $\sigma=\pm1$ store an integer upper bound $H_j(\sigma)$ on $\sigma D x_j$, or $+\infty$. Start with $H_0(\sigma)=\sigma D$ and both bounds infinite for every other coordinate. In any valid inequality $s+D\sum_j a_j x_j\ge0$, isolate each nonzero term with $\sigma=\operatorname{sgn} a_j$. The following is an upper bound on $-\sigma D x_j$.

$$
\left\lceil
\frac{s+\sum_{k\ne j,\ a_k\ne0}|a_k|H_k(\operatorname{sgn}a_k)}
{|a_j|}
\right\rceil .
$$

Take the minimum with $H_j(-\sigma)$. Compute the numerator directly by a sum before the term and a sum after it. An infinite numerator gives no update. This also handles a unique unbounded term without subtracting infinities. For a finite numerator use division with nonnegative remainder, adding one exactly when the remainder is positive. This rounds outwards even for a negative numerator.

Use four sweeps in the production order. First take the scalar inequalities, then both signs of equations, all with $s=0$. For a Gram block impose each diagonal's nonnegativity and save its current upper bound in units of $1/D$. Those bounds remain valid as intervals shrink. If diagonal bounds $u,v$ are finite then $D|G_{ij}(x)|\le\sqrt{uv}$ by positivity. Use both signs of that entry with $s=\lceil\sqrt{uv}\rceil$, using an integer square root and an exact square comparison. If either bound is zero, use $s=0$ even when the other is infinite. Skip other infinite cases. Inductively these operations retain every feasible real point. A zero multiplier in the expansion does not prevent the corresponding row from tightening an interval.

Finally require the integer upper bound $\sum_{j:r_j\ne0}|r_j|H_j(\operatorname{sgn}r_j)$ to be finite and strictly negative. This contradicts nonnegativity. The optional second test uses $r_0+10\sum_{j>0}|r_j|<0$ independently of the intervals.

## Controls

[Small examples](audit_five_control.py) check both signs of non-dyadic endpoints and the irrational boundary $y=\pm\sqrt{2}/3$ of a two-column Gram with diagonals $1/3,2/3$. A zero diagonal forces its off-diagonal entry to vanish even when the other diagonal has no finite upper bound. A hand-expanded factor checks cross terms. Malformed files and rows are rejected.

A separate control uses
$$
G(x)=\begin{pmatrix}1&1&x\\1&1&-1\\x&-1&1\end{pmatrix},
\qquad v=(1,-1,-1)^\top.
$$
The form $v^\top Gv=-1-2x$ gives a strict interval contradiction at $x=1/3$. The bound ten alone fails. With $x=-1/2$ that same form is exactly zero and the checker rejects it.

The extended control `--paths` takes the 34 file and appends zero multipliers in memory for the three-list and path rows. The new rows can still affect interval propagation. The control checks the original integer residual totals, a scaled interval bound at least as strong as before and exact agreement with the production checker on the extended model. This checks compatibility of the assembly and arithmetic.

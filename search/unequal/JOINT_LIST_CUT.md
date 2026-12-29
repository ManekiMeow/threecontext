# Exact scalar cuts from a failed completion

[Generator and standard-library replay](list_cut.py) · [Matrix groups](JOINT_LIST_MEANS.md#which-tests-must-be-coupled)

For a proposed ordinary moment table $x$, search for an integer
inequality ruling it out for **every choice of mixed class products**
$q$. These are the independent coordinates after zero sums and
[transpositions](JOINT_QUOTIENT.md#mixed-class-products). The result
also gives a radius of exclusion around $x$. This is a local diagnostic.

## What the files prove

Use the [round 13 archives](ROUND13.md#two-failed-proposals), taking
the exact decimal of each coordinate in the JSON file. Vary every
ordinary coordinate other than the constant one by at most $10^{-6}$.
Allow the independent mixed products to vary arbitrarily.
**Neither box contains a table passing $V,L,Q,F,K$ together.** In
a separate test, fix the ordinary moments at the archived point and
allow the same diagonal shift on every matrix after dividing $F$ by
20 and $K$ by 400.

| Point | Required shift strictly greater than | Distance lower bound rounded down | Correcting squares |
|---|---:|---:|---:|
| [YZ](list_cut_YZ.json.gz) | 7.1098 | $1.3821\cdot 10^{-6}$ | 45 |
| [XYZ](list_cut_XYZ.json.gz) | 8.4943 | $1.0198\cdot 10^{-6}$ | 53 |

The two bounds in a row are **separate**. A large raw shift can
correspond to a small guaranteed distance in the stored coordinates.
The shifts concern only the specified small matrices with ordinary
moments fixed. They are on a different scale from the objectives of
the large numerical searches.

```sh
python3 -B -S list_cut.py YZ --read list_cut_YZ.json.gz --radius 0.0000013821
python3 -B -S list_cut.py XYZ --read list_cut_XYZ.json.gz --radius 0.0000010198
python3 -B -S list_cut.py YZ --read list_cut_YZ.json.gz --shift 7.1098
python3 -B -S list_cut.py XYZ --read list_cut_XYZ.json.gz --shift 8.4943
```

## Turning floating-point multipliers into a necessary inequality

Write $G_h(x,q)$ for the integer-coefficient Gram matrices in the
chosen groups. Use each group's divisor $s_h$ as above, with $s_h=1$
elsewhere except for the optional [balance test](JOINT_LIST_BALANCE.md)
where $s_h=3$. The shifted test is $G_h(x,q)+t s_h I\succeq 0$.
The stored integer vectors $w$ give a nonnegative sum
$$
 \sum_{h,w} w^\top G_h(x,q) w + t\sum_{h,w}s_h\|w\|^2 .
$$
Each file specifies the groups and the integer vectors for each
matrix. Their origin in the dual of the [small SDP](probe_list_means.py)
has no role in the validity of the sum.

Rounding can leave a residual in $q$. For these groups no diagonal
entry involves $q$. Express the negative of the residual as a linear
combination of the mixed parts of off-diagonal entries by rational
elimination. For a required coefficient $z$ on entry $G_{ij}$ add
$$
 \frac{|z|}{2}(e_i+\operatorname{sign}(z)e_j)^\top
 (G_h+t s_h I)(e_i+\operatorname{sign}(z)e_j).
$$
This supplies the desired term and a diagonal cost
$|z|(G_{ii}+G_{jj})/2+t s_h|z|$. It introduces no other mixed
coefficients. The replay clears denominators and verifies that the
mixed coefficients all vanish exactly.

The resulting necessary inequality is $f(x)+t c\ge 0$, with $c>0$.
For a nonnegative radius $r$ the replay checks
$$
 f(x_0)+r\sum_{j\ne0}|f_j|+t c<0 ,
$$
using the coefficients of $f$, the exact decimal center $x_0$ and a
fixed constant coordinate $x_0[0]=1$. This excludes the whole box.
The linear part of this test also gives a valid cut on ordinary
moments in any subsequent solve of the same case.

To try a new point use `--file PATH` with the appropriate case
and either `--read` to transfer a cut or `--write NEW.json.gz`
to generate and check one with NumPy, SciPy and Clarabel. Generation
may fail. Success on a new point still only separates the stated box.

## Transfer to the fresh solve

The [fresh YZ point](proposal_YZv.json.gz) has different ordinary
moments. All four scalar variance rows are positive there. The ten-root
[balance](JOINT_LIST_BALANCE.md) scalar divided by three is about
$-51.81$. The full $V,L,Q,F,K$ combination from **the old point**
still rejects the new one, with a radius of $4.4\cdot10^{-7}$.
Fitting [a new cut](list_cut_YZv.json.gz) raises that guaranteed radius
to $6\cdot10^{-7}$. Both comparisons allow all independent mixed
products to be reassigned. Replay with

```sh
python3 -B -S list_cut.py YZ --file proposal_YZv.json.gz --read list_cut_YZ.json.gz --radius 0.00000044
python3 -B -S list_cut.py YZ --file proposal_YZv.json.gz --read list_cut_YZv.json.gz --radius 0.00000060
```

These cuts help diagnose the choice of constraints for a later solve.
The [global exclusion of YZ](JOINT_FIVE.md#a-five-must-also-start-in-the-eleven)
uses separate integer multipliers and neither of these scalar cuts.

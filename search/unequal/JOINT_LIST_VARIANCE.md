# Variance of the projected lists over all root events

[Rows](joint_list_variance.py) · [Direct check](control_list_variance.py) · [Incidence data](JOINT_INCIDENCE.md)

For a fixed physical order $A,B,C$ of sizes $a,b,c$, let $A,B,C$ also
denote their orthogonal projections. Write $f_i$ for the phased event
vectors, which sum to $\psi$ in each context. Use the actual lists
of a triangle-free extension. No restriction on degrees, field or
dimension is needed.

For $i\in A$ put $n_i=\sum_{j\in N_B(i)} f_j$ and
$m_i=\sum_{j\in N_C(i)} f_j$. Take the six columns
$$
 V_i=(I-A)(n_i,m_i,Bf_i,Cf_i,CBf_i,BCf_i).
$$
A single event gives a positive Gram. The improvement comes from
subtracting the Gram of the **sum over events**, which is available
without extra variables. For $D=B,C$ put
$W_D=\sum_{j\in D}d_A(j)f_j$. Counting neighbors from the opposite
end and using $A\psi=B\psi=C\psi=\psi$ gives
$$
 \sum_{i\in A} V_i=(I-A)(W_B,W_C,0,0,0,0).
$$
For real parts of Hermitian Grams we therefore have
$$
\begin{aligned}
 K &=100\sum_{i<j\text{ in }A}\operatorname{Gram}(V_i-V_j)\\
   &=100a\sum_{i\in A}\operatorname{Gram}(V_i)
     -100\operatorname{Gram}\left(\sum_{i\in A}V_i\right)\succeq 0 .
\end{aligned}
$$
Average after both terms have been formed. Keep one order with
$b\le c$ for each root size. The ordered degrees in the two lists
and the two opposite mixed projections are exchanged together.

## Obtaining the matrix

Use the indices $(1,2,3,4,7,8)$ of the [incidence Grams](JOINT_INCIDENCE.md).
The first term is $a^2\sum_d(\mathcal T_d-\mathcal A_d)$ on these
indices. Each stored table already includes scale 100, a uniform
root and the indicator of its degree $d$.

The correction has just a leading two-by-two block. For each pair
$y,z$ in the respective source contexts use
$$
100 d_A(y)d_A(z)\operatorname{Re}\big(f_z^* f_y-f_z^*A f_y\big).
$$
For two events in the same source of size $n$, sum the diagonal
using $10n$ times $d_A^2$ times the difference of the root moments
`t` and `w`, with $A$ as the first target. For distinct events the
first inner product vanishes. Use the marked pair projection onto
$A$ and the factor $10n(n-1)$ times the degree product since the
pair data include a factor ten. For $y\in B,z\in C$ use both
products in order $(B,C,A)$ with $10bc$ times the degree product.

An explicit scalar row uses $v=(3,3,2,2,2,2)$ in $v^\top K v\ge0$.
This also makes the test available when fitting a multiplier using
only linear inequalities and Gram diagonals. The unscaled comparison is
$$
 a\sum_{i\in A}\big\|(I-A)
 (3(n_i+m_i)+2(B+C+CB+BC)f_i)\big\|^2
 \ge 9\big\|(I-A)(W_B+W_C)\big\|^2 .
$$

## Checks and numerical motivation

Run `python3 -B -S control_list_variance.py`. The control expands
each pairwise difference from the physical vectors. All entries
and scalar forms agree on H33, the two refinements and the
formal complex example. The seven matrices on the three realizations
pass integer PSD checks. The two matrices on the indefinite complex
example test identities only.

With scale 100 the first shifted $YZ$ proposal gave the following
values for the scalar comparison, with no count fixed.

| Root size | Sum of squared norms with factor $a$ | Squared norm of sum | Difference |
|---|---:|---:|---:|
| 10 | 167.91 | 321.10 | $-153.19$ |
| 11 | 91.24 | 309.94 | $-218.71$ |

These are evaluations on an approximate solution of a reduced model.
They motivate adding `--variance` in the [directional model](JOINT_FIVE.md).
They give no lower bound on the violation after reoptimization.

## Keeping each root degree separately

The stronger option `--strata` lets the coefficients of $Bf_i,Cf_i$
depend on the ordered degree $d$ of $i$. Use the following columns
for each $i\in A$, all projected by $I-A$.
$$
 \left(n_i-\frac{W_B}{a},\ m_i-\frac{W_C}{a},\ CBf_i,\ BCf_i,\
    \left(\mathbf1_{d(i)=d}Bf_i,\mathbf1_{d(i)=d}Cf_i\right)_d\right).
$$
Take $100a$ times their real Gram summed over $i$ and averaged over
physical orders. The leading block is the corresponding part of $K$.
Different degree pairs give zero cross blocks. The last columns have
**no** mean subtracted. Only their sums across all degree classes
necessarily have zero mean after projection. Summing them back and
reordering gives $K$.

All products with the uncorrected columns come from the same
incidence data, now retaining the indicator of $d$. For a mixed
entry with the first column we need to subtract
$$
 100\sum_{i\in A:\ d(i)=d}\operatorname{Re}\langle Y f_i,(I-A)W_B\rangle,
 \qquad Y\in\{B,C\}.
$$
Put $J=\psi\psi^*$. We can subtract $3\psi$ from $W_B$ since
$(I-A)\psi=0$. Thus the correction is a sum over $i$ as above
and $j\in B$ of $100(d_A(j)-3)$ times
$$
 \operatorname{Re}\left(
 \langle Y f_i,f_j\rangle-p_ip_j
 -\langle (Y-J)f_i,(A-J) f_j\rangle\right).
$$
For $Y=B$ the first product is $\langle f_i,f_j\rangle$.
For $Y=C$ use the shared projection onto $C$. Both centered products
with $A-J$ are in the [full quotient](JOINT_QUOTIENT.md), already
summed over the two ordered degree classes. Multiply the direct pair
average by $ab$, with no further multiplier on the quotient.
Exchange $B,C$ for the second column, reversing the root degree.

Also include an explicit scalar square with coefficients $3,3,2,2$
and, for degree $(h,k)$, the pair
$(20-3h-2k,20-2h-3k)$. This is one choice of linear combination for
the fit. The matrix permits arbitrary real coefficients. The $YZ$
proposal above gives approximately $-335.76$ and $-329.97$ in this
direction for root sizes ten and eleven. As before the violations
concern that point only.

The [degree check](control_list_strata.py) constructs all columns with
their actual vector means, reconstructs the quotient from projected
class sums and checks every entry and the scalar combination.
Run `python3 -B -S control_list_strata.py`. The control covers 392
formal complex entries and 816 physical entries, including seven
integer PSD checks on H33 and its splits.

## Reusing the rejected points

[YZ](proposal_YZ.json.gz) and [XYZ](proposal_XYZ.json.gz) contain the
floating-point coordinates of two shifted relaxations. Each file
stores the variable names as strings so changes to coordinate order
are harmless. The files are **neither graphs nor certificates**. Both
fail several necessary conditions, including the scalar tests here.
They are useful for quickly testing a proposed new condition in both
open directional cases.

Run the following with the standard library from this directory.

```sh
python3 -B -S probe_five.py YZ
python3 -B -S probe_five.py XYZ
```

[The probe](probe_five.py) checks equality of the coordinate sets and
reports the counts and the two scalar differences. To test another
form use `s, x = probe_five.load("YZ")` and evaluate the form on
`x` before applying any fit. For $XYZ$ the differences on a ten
and the eleven were approximately $-207.75,-216.85$ in the first
test and $-399.31,-305.18$ with the degree-dependent coefficients.

The proposals were made with Clarabel 0.11.1. To request new numerical
points using the same options, run the following separately in an
environment with NumPy, SciPy and Clarabel. These solves are expensive
and unnecessary for checking the archived coordinates. Solver iterates
can vary with hardware and numerical libraries.

```sh
python3 -B joint_five_solve.py YZ --lean --cycles --triples --paths --frames --save-only --save YZ.npz
python3 -B joint_five_solve.py XYZ --lean --compact --cycles --triples --paths --frames --conditional --threads 2 --save-only --save XYZ.npz
```

The `x` array of each saved proposal contains the primal variables
after the shift coordinate is discarded and the initial constant one
is restored. The other arrays are numerical multipliers. Only `x`
was retained in the two archives.

## Coefficient audit of the two open directions

Run `python3 -B -S audit_list_variance.py YZ XYZ` for the
[separate coefficient calculation](audit_list_variance.py). It uses the
[independent profile catalogue](index_joint.py) and the model's map from
coordinate names to column numbers. It reconstructs the projected list
products, the reversed-degree correction and its pairing with every
transfer class in named coordinates. In particular it restores the omitted
last class by a zero sum, including after transposing equal-size contexts.
It compares the integer coefficients before substituting any numerical
proposal or using any equations to identify forms.

| Case | Ordinary Gram entries | Degree-resolved Gram entries | Scalar forms |
|---|---:|---:|---:|
| YZ | 72 | 628 | 4 |
| XYZ | 72 | 884 | 4 |

All 1,656 entries, counting both triangles, and all eight scalar forms
agree. This audit covers the two variance families. The direct vector
checks above test their interpretation on physical and formal examples.
The rest of the model has its own [condition index](JOINT_INDEX.md).

For the effect of leaving mixed class products free, see the
[rank calculation and one-coordinate example](JOINT_LIST_COUPLING.md).

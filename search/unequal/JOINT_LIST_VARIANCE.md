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

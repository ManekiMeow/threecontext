# A spectral bound for thirty-nine edges between tens

Suppose a triangle-free extension between two positive tens has
one degree-three event and nine degree-four events on each side.
Call the former low, the latter high. The third context, probabilities
and dimension are arbitrary, over either field. Two events on the
same side are exceptional partners if their codegree in the opposite
ten is zero or three.

**Both sides have the same number $D$ of exceptional pairs, and
$1\le D\le7$.** In particular the pair contains between 13
and 19 four-cycles counted as distinct squares. The lower bound is
the [disjoint pair theorem](ALL_INTERSECT.md) applied if $D=0$.

## Reflected moments

Orient the incidence matrix $H$ with rows on the side given by
[reflection](FOUR_REGULAR.md). Put
$$
M=(J/2-H)(J/2-H)^T.
$$
Since all probabilities are at most $1/9$, some omitted row $o$
has $\sum_{i\ne o}(\sqrt M)_{ii}\ge27/2$. Let $x$ be the low row,
$\chi$ the indicator column of the low column and $t=\chi_x$.
Repeated lists are impossible by merging as in the four-regular
case. Write $h_{ij}$ for codegrees, $r_i=h_{ix}-1$ for high rows,
$d_i$ for the number of exceptional partners, and $m_i=(M^2)_{ii}$.

The diagonal of $M$ is $5/2$. Distinct high rows have entry
$h_{ij}-3/2$, and the low row has entries $r_i$ against them.
Using $\sum r_i=-t$ and
$r_i^2=r_i+2\mathbf1_{r_i\in\{-1,2\}}$ gives
$$
m_i=33/4+r_i+2d_i\quad(i\ne x),\qquad
m_x=25/4-t+2d_x,\qquad
\operatorname{tr}M^2=161/2-2t+4D.
$$
This trace is unchanged by transposition, proving equality of $D$.
Alternatively the sum of all unordered codegrees equals 57, and
$\binom h2=h-1+\mathbf1_{h\in\{0,3\}}$ gives $12+D$ squares
on each side. Also
$$
M\mathbf1=\tfrac32\mathbf1+e_x-\chi,\qquad
\mathbf1^TM^2\mathbf1=41/2-2t.
$$

The ten eigenvalues have sum 25. Cauchy applied to nine centered
values bounds the other by $5/2+\sqrt{.9(18-2t+4D)}$. Let $u$ be
the next thousandth strictly above the square root of this bound.
As in the [spectral budget](REGULAR_BUDGET.md), sum
$(\lambda-q^2)^2\le(u+q)^2(\lambda-2q\sqrt\lambda+q^2)$
with $q=27/20$, weighting each eigenvector by its squared norm
outside $o$. These weights sum to nine and give
$$
161/2-2t+4D-m_o-45q^2+9q^4
\le(45/2-27q+9q^2)(u+q)^2.
$$

## Counts at the omitted row

If $o=x$, let $a,c$ count its partners of codegree zero and three.
Then $c\le1$ by [uniqueness of inclusion](ONE_STEP.md). The partner
counts in order of increasing codegree are
$(a,9-a-b-c,b,c)$ with $b=a-2c-t$, so $a\le6$.

If $o$ is high put $p=\chi_o$, $r=r_o$. The counts for codegrees
zero and three being $a,b$, the full list of counts is
$$
(a,6-2a+b+p,3+a-2b-p,b),
$$
by the codegree sum $12-p$. Remove $x$ from position $r+1$,
starting at zero. If $r=-1$ then $tp=0$. If $r=2$ then $p=t$.

Let $U$ be the four columns meeting this high $o$. Counting within
$U$ and across its cut as in the four-regular argument gives codegree
sums
$$
9+d_o-p,\qquad 30-p-2d_o-(r+1),
$$
respectively. The term $r+1$ accounts for the low row having one
fewer contact. Among the six internal pairs and the 24 crossing
pairs this forces at least $d_o-p-3$ threes and $2d_o+p+r-5$ zeros.
Thus $D\ge3d_o+r-8$.

Use all nonnegative counts meeting these restrictions and $d_o\le D$,
with $D$ ranging from 8 to 45. The scalar test leaves only the
following numbers of profiles, each excluded by the grouped test below.

| $D$ | $t=0$ | $t=1$ |
|---:|---:|---:|
|8|45|44|
|9|18|29|
|10|3|13|
|11|0|2|

## Grouped moments

Keep $x$ and $o$ as singletons, counting a coincidence only once.
Group all remaining rows by codegree with $o$. In the single case
$D=8$, $o=x$, $t=1$, counts $(5,0,4,0)$, split the last nonempty
group into two pairs by contact with the low column. Indeed that
column needs two more incidences and disjoint partners cannot use it.

Put $T=\sqrt M/4$. For each group $i$ let $v_i$ be its indicator,
$n_i$ its size, and $c_i=v_i^T\chi$. Take $0\le c_i\le n_i$, fixing
the values on $x,o$ and in the split case. For $l=0,\ldots,4$ use
$$
Y_l(i,j)=v_i^TT^lv_j,\qquad
z_l(i)=\sum_{a\in i}(T^l)_{aa}.
$$
At singletons $z_l(i)=Y_l(i,i)$. The following two matrices are
positive semidefinite for $X_l=Y_l$ and for each scalar sequence
$X_l=n_i z_l(i)-Y_l(i,i)$ with $n_i>1$:
$$
[X_{a+b}]_{a,b=0}^2,\qquad
[uX_{a+b+1}-4X_{a+b+2}]_{a,b=0}^1.
$$
These are Gram tests as in the [four-moment proof](REGULAR_MOMENT.md)
with $T(uI-4T)$ in the second test. The scalar sequences sum the
moments of differences $e_j-e_k$ over the unordered pairs in
the group.

Use $Y_0=\operatorname{diag}(n_i)$, $z_0(i)=n_i$ and
$32z_2(i)=5n_i$. Let $\alpha_j$ be the constant entry of $2Me_o$
on group $j$. For $l=0,1,2$ impose
$$
32Y_{l+2}(o,i)=\sum_j\alpha_jY_l(j,i).
$$
Use the identities for $M\mathbf1$, $\mathbf1^TM^2\mathbf1$ and
$\operatorname{tr}M^2$ above, summing over groups. The omitted
trace condition is $8\sum_{i\ne o}z_1(i)\ge27$.

For a pair of groups use the count $E_{ij}$ of ordered exceptional
pairs across them, between zero and $N_{ij}=n_i(n_j-\mathbf1_{i=j})$,
with the exact value at $o$. The sum of $d_a$ on group $i$ is
$\sum_j E_{ij}$. Thus the displayed $m_a$ formulas give
$256z_4(i)$ by summing on each group, using
$\sum_{a\in i}r_a=16Y_2(x,i)$ for a high group. Finally
$$
-E_{xi}\le16Y_2(x,i)\le n_i+E_{xi}\qquad(i\ne x)
$$
by the possible $r$ values. Between high groups
$$
|32Y_2(i,j)-5n_i\mathbf1_{i=j}|\le N_{ij}+2E_{ij}
$$
by the moduli one and three of the off-diagonal entries of $2M$.

Run `python3 -B -S tt39_bound.py` for the
[profile and integer checks](tt39_bound.py) of the
[154 certificates](tt39_bound.json.gz). For the
[residual rule](MODEL.md), every coordinate has modulus at most
100 by counting and $\|T\|\le1$ on the tested profiles.

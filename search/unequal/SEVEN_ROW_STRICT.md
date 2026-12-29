# A singleton in a ten leaves at most one other low event

**Theorem.** For any seven events $I$ in a positive context facing
a ten,
$$
H=3\sum_{i\in I}\sqrt{p_i}<6.970,\qquad
9\sum_{i\notin I}p_i>2.0591 .
$$
Here the omitted sum is in the source context. The source and remaining
context have arbitrary sizes. The result holds over either field in
any dimension.

In particular, suppose one event of a ten facing a ten has only one
neighbor toward either other context. Then **at most one other event
of its ten can have degree at most two toward either side combined**.
This holds in every triangle-free extension. Indeed the
[singleton bound](../../exclusions/20-single-neighbour.md) and
[degree-two bound](SIMPLEX.md) give the scaled mass of such three
events at most
$$
9/25 + 2(45/53)<2.0591,
$$
a contradiction. The third context's size is irrelevant.

## Adapting the eight-row argument

Use the notation and identities of [the eight-row proof](EIGHT_ROW_STRICT.md)
with **seven** rows. Consider the contrary assumption $H\ge6.970$.
The variance threshold is now $R<12$. Indeed a singular value at
least $b=1.223$ would give
$$
H\le b+\sqrt{6(7-b^2)}<6.970.
$$
Otherwise apply the same bound on the square root with $a=.958$.
If $R\ge12$ then
$$
H\le 7a+\frac{7(1-a^2)}{2a}
-\frac{24/81+7(1-a^2)^2}{2a(a+b)^2}<6.970 .
$$

The minimum number $m$ of same-parity pairs is nine. Thus the
only possible class sizes up to exchange are $(2,5),(3,4)$ with
$m=11,9$ respectively. Again the unweighted products within a
class have magnitude two and those outside have magnitude zero.
The total deficit-weighted number of disagreements in same-class
pairs satisfies $Z\le(R-m)/4<3/4$, so there is a column agreeing
on every such pair.

Normalize row signs $\Theta$ by this column as before. The same
block matrix $N_0$ with blocks $8I_k+J_k$ and $L=3N_0^{-1/2}$ gives
$$
H\le H_0=\frac{5\sqrt8+\sqrt{8+s}+\sqrt{15-s}}3,
$$
where $s$ is one class size. At sizes $(2,5)$ this is less than
$6.970$, so the classes have sizes three and four, and
$H_0<6.97429$.

## The state equation

With $B=\sqrt{N_0}$ and $e=r-w-B\Theta u$ as before,
$$
.86\|e\|^2+1.75Z\le162(H_0-H)<.70. \tag{1}
$$
In fact the least eigenvalue of $L$ is $3/\sqrt{12}>.86$, and
$36c_k>1.75$ for $k=3,4$. Thus $Z<.4$ and $\|e\|<1$.

Two opposite signs of $\Theta$ in one class would give
$|e_i-e_j|+2z_{ij}>1.57$, since $1.970\sqrt8>4+1.57$ and
$2\sqrt8<8-1.57$. By the same sum over the at least $k-1$ such
pairs, this forces $\|e\|^2\ge(2/3)(1.57-Z)^2$, contradicting
(1). The signs thus agree inside each class, and we may return to
the physical signs.

All row sums lie strictly between zero and six by
$\sqrt{11}-.03\sqrt{12}\le(Bu)_i\le\sqrt{12}$,
$|w_i|\le1$ and $|e_i|<1$. This gives the two classes of degree
four and three, of sizes $s,t$ respectively. No common column
exists by the identical intersection argument, since $s,t\ge3$.
Consequently
$\bar w_s+\bar w_t\ge-2Z/3$ as before. The sum of the two means
of $Bu$ is at least
$$
\sqrt{11}+\sqrt{12}-.03\max_{k=3,4}\frac{\sqrt{8+k}}k
>6.747 .
$$
We conclude that
$$
\bar e_s+\bar e_t\le-.747+2Z/3<0,\qquad
\|e\|^2\ge\frac{12}{7}(.747-2Z/3)^2,
$$
again contradicting (1). In both contradictions substituting the
lower bound into (1) gives a quadratic with negative discriminant.

Thus $H<6.970$. If the omitted scaled mass were at most $2.0591$,
the seven scaled probabilities in $[0,1]$ would sum to at least
$6.9409$. Concentrating the deficit gives $H\ge6+\sqrt{.9409}=6.970$.

Run `python3 -B -S seven_row_strict.py` for the
[rational checks](seven_row_strict.py). All decimals are exact.

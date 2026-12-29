# Subtract each two-neighbor center once

Assume a maximal triangle-free extension and distinct C-lists of
members of A. Both conditions hold at 31 for positive events in a
maximal extension, by merging if a list repeats. The argument works
in any dimension for real and complex vectors. It does not impose
a minimum or maximum degree.

Fix the order $(C,A,B)$, with sizes $(c,a,b)$. At fixed
$d=(r,t)=(d_A(y),d_B(y))$ and $U$, take all ordered pairs of
distinct $y,z\in C$ sharing at least one A-neighbor and with
$D=N_B(y)\cup N_B(z)$ of size $U$. Count each pair once.

Remove each $(y,z)$ for which a member $x\in A$ has
$N_C(x)=\{y,z\}$. This $x$ is unique by distinctness.
By triangle freedom and maximality,
$D=B\setminus N_B(x)$ since a missing edge of $x$ to $B$ has a
witness in its two-element list. Therefore all terms to remove
are recovered exactly from edges $(y,x)$ with
$d_C(x)=2, d_B(x)=b-U$ and the specified $d$. No multiplicity
of common A-neighbors appears. In particular this subtraction
differs from [the capacity bound](JOINT_CAPACITY.md) which sums
over all common neighbors.

For each remaining pair take ten times the real Gram matrix of
$$
\psi,\ f_y,\ S(N_A(y)),\ S(N_B(y)),\ P_B f_y,\ S(D),\ f_z .
$$
Here $S$ sums the state-weighted event vectors and $P_B$ projects
onto the span of $B$. As in [the four-cover test](JOINT_TRIPLES_COVER.md),
the pair $(y,z)$ provides all seven columns. In a pair $(y,x)$ the
third column includes $f_x$, the sixth is $\psi-S(N_B(x))$, and
the last is the cell of $C$ containing the sole other neighbor of
$x$. Take $c(c-1)$ times the first average minus $ca$ times the second
in a fixed order. The sum is PSD. The scalar inequalities sum
$10(1-9p_i)$ over the partition
$\{y\},\{z\},C\setminus\{y,z\}$, the list $N_A(y)$ and its complement,
and the three parts $N_B(y),D\setminus N_B(y),B\setminus D$.
Use the same averaging over physical orders as in the marked tables.

Call `joint_triples_two.apply(s)` with these assumptions in every
order. No additional moment coordinates are needed. The 2,477 screened
profiles for degrees two to four give 81 blocks, including 36 where
the initial pair list is empty. The latter force the corresponding
edge frequencies to vanish. For example $U>4+t$ is impossible.

Run `python3 -B -S control_triples_two.py` from the directory of the
other joint model scripts. Three labelled maximal supports of sizes
$(10,10,11)$ in different orders give 50 removed and 14 unmatched
ordered pairs in 16 active groups. The control checks the assumptions
and compares 912 entries and slacks directly with the unmatched pairs.
It uses exact signed flows for formal, indefinite Grams and makes
no claim that these supports admit quantum realizations.

The [second subtraction](TWO_CELLS.md) retains both projections of
the sum of the two neighboring event vectors. It uses a different
grouping of the very same injection.

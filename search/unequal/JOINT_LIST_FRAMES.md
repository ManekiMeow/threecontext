# A centered frame inequality for the two lists

[Assembler](joint_list_frames.py) · [Direct check](control_list_frames.py) · [Frame bound at a root](JOINT_REVIEW_TOTAL.md)

This uses the full quotient and incidence data in a different way from
[projected list variance](JOINT_LIST_VARIANCE.md). The new scalar test
uses opposite signs on the two lists. The derivation holds over both
fields without a dimension assumption.

For a physical order $A,B,C$ of sizes $a,b,c$, take the eight columns
$$
X_i=(n_i,m_i,Bf_i,Cf_i,Cn_i,Bm_i,CBf_i,BCf_i),\qquad
D=(B,C,B,C,C,B,C,B),
$$
where $i$ ranges over $A$, and $n_i,m_i$ are its sums of weighted
neighbors in $B,C$. Each column lies in the corresponding context $D_j$.
Write $J=\psi\psi^*$, $E=I-J$, $A'=A-J$ and let $G$ denote the real
part of a Hermitian Gram. Set
$$
L_{jk}=(H-20)(H[D_j=D_k]-20),\qquad
K(X)=L\circ G(EX)-400G(A'X).
$$
Here $\circ$ means entrywise multiplication, $H>20$ bounds
$20(A+B+C-3J)$ from above, and $H=41$ for $(10,10,11)$. For any
column list with the stated containing contexts, $K(X)\succeq 0$ by
[eliminating the root component](JOINT_REVIEW_TOTAL.md#eliminate-the-root-component).

Apply this to all differences $X_i-X_j$ over unordered pairs of roots.
Writing $Z=\sum_i X_i$, add the positive matrix $400G((I-A)Z)$.
Since $E=A'+(I-A)$ with orthogonal summands, this gives
$$
\begin{aligned}
0 &\preceq \sum_{i<j} K(X_i-X_j)+400G((I-A)Z)\\
  &= a\sum_i K(X_i)-K(Z)+400G((I-A)Z)\\
  &= a\sum_i K(X_i)+(400\mathbf1\mathbf1^\top-L)\circ G(EZ).
\end{aligned}
$$
This avoids the unavailable products of $AC\sum_i n_i$ and $AB\sum_i m_i$.
Multiply the last expression by 100 and average over physical orders of
the given sizes. The first term is $a^2$ times the sum over ordered
root degrees of the existing rooted frame tables. The multiplier on each
entry of $G(EZ)$ is $H(20-(H-20)[D_j=D_k])$.

## Obtaining the correction

Put $W_B=\sum_{j\in B}(d_A(j)-3)f_j$ and similarly $W_C$. Shifting all
degrees by three subtracts $3\psi$, which disappears under $E$ and
under every centered projection. All transfer columns of $Z$ sum to
$\psi$ except the two using the neighbor lists. Only positions
$1,2,5,6$ in one-based order contribute to $EZ$. They give the four vectors
$$
(EW_B,EW_C,ECW_B,EBW_C).
$$
For a single source $B$ compute the first diagonal using
$100(p_j[j=k]-p_jp_k)$ and its projected diagonal using
$100(\operatorname{Re}\langle f_j,Cf_k\rangle-p_jp_k)$, both weighted by
the product of the shifted degrees. The projected diagonal is also the
mixed entry for these two vectors. For distinct $j,k$ multiply profile
averages by $b(b-1)$ and use the order $(B,C,A)$. On a repeated mark
use $b$ times the rooted $10t-t^2$ and $10tq-t^2$ respectively. Exchange
$B,C$ for the other two diagonals.

The product of $EW_B$ with $EW_C$ uses the corresponding $bc$ times
profile averages. Its value is unchanged if just one vector is projected
into the other context. For the product of $ECW_B$ and $EBW_C$, use the
first mixed entry of the [full quotient](JOINT_QUOTIENT.md) in order
$(B,C,A)$, multiplied by both shifted degrees and summed over class
pairs. The quotient already uses scale 100 and sums over both events.
No new coordinates are required.

## Retaining two exterior vectors separately

Let $P=I-A$. The matrix used by the checker has order ten. It keeps
the preceding eight columns as a principal block and includes the
exterior vectors of the two list totals separately. Before multiplying
by 100 and averaging, it is
$$
\left(\sum_{i<j} K(X_i-X_j)\right)\oplus 0_{2\times2}
 \;+\; G(20PZ,\ 5PW_B,\ 5PW_C).
$$
Both terms are positive semidefinite. The extra columns allow separate
control of the contributions of $PW_B$ and $PW_C$. For example, subtract
four times each extra column from the corresponding list column by
congruence, then keep positions $1,2,3,4,7,8$. This gives the pure
pair-difference frame on these six positions because every remaining
exterior component vanishes. The full matrix also keeps the two
transfers of the lists in positions 5 and 6.

The bottom two-by-two block is 25 times the [list correction](JOINT_LIST_VARIANCE.md#obtaining-the-matrix).
The first two rows against the new columns are 100 times that same
correction. Both factors multiply a correction that already includes
the common scale 100. The only other new products needed pair
$PCW_B,PBW_C$ against $PW_B,PW_C$. For any $U,V$ use
$$
(PU,PV)=(EU,EV)-(EU,(A-J)V),
\qquad (x,y)=\operatorname{Re}(x^*y).
$$
The first term comes from the four-vector Gram above. For $U=CW_B$
and $V=W_B$, the second term uses the [same-source products](joint_list_means.py)
in order $(B,C,A)$, with projections onto $C,A$. Exchange $B,C$ for
$U=BW_C$ and $V=W_C$. When the sources differ use the two remaining
[quotient entries](JOINT_QUOTIENT.md#mixed-class-products) in order
$(B,C,A)$. The third pairs $ECW_B$ with $EAW_C$ and the second
pairs $EAW_B$ with $EBW_C$. Weight every pair by the two shifted
degrees toward $A$, using the last target position in each order.
The placement of the two mixed entries matters when $b\ne c$.

## Checks

Run `python3 -B -S control_list_frames.py` to compare each entry against
the three separate context slots in the frame bound, using the centered
vectors $aX_i-Z$ and adding the augmented exterior Gram formed from the
actual totals. The formal complex example checks 200 identities only.
For H33 and its splits the generic frame cap is 60. These examples give
700 entry comparisons and seven integer PSD checks.

The scalar direction is $(1,-1,1,-1,-2,2,-2,2,1,-1)$. The table includes
the factor 100 and divides by 400 for display. The first values use
only the summed rooted test. The next values take the eight-column
principal block, setting the two extra coefficients to zero. The last
values use the full direction.

| [Archived point](JOINT_LIST_VARIANCE.md#reusing-the-rejected-points) | Root | Before | Eight columns | Ten columns |
|---|---:|---:|---:|---:|
| YZ | 10 | −1.10 | −137.93 | −138.50 |
| YZ | 11 | −194.48 | −376.52 | −383.81 |
| XYZ | 10 | 78.84 | −77.88 | −79.01 |
| XYZ | 11 | 75.28 | −133.43 | −143.37 |

The two archived points were obtained with different subsets of tests.
A negative value excludes only the indicated point. No conclusion about
feasibility after reoptimization follows.

Use `--list-frames` to include these two matrices and scalar rows in
a directional proposal or its replay. The correction contains mixed
products, so a change of quotient coordinates can affect this diagnostic.

In the six-column pair-difference frame obtained by subtracting the
exterior vectors, the direction $(-2,1,2,-1,4,-8)$ gives $-89.29$
in $YZ$ and $-24.46$ in $XYZ$ at root size ten on the same archives,
again divided by 400. [These values](JOINT_LIST_MEANS.md#which-tests-must-be-coupled)
are independent of every mixed quotient coordinate.

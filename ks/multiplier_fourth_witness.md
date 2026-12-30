# Where the fourth-order aggregate test stops

Use the notation of `multiplier_fifth.md`. For each of
$p=1801,1933,2089,2281,2341,3457$ the all-sixth-powers pattern admits
rational affine-invariant moments of the aggregate projections through
order four satisfying **all of the following tests simultaneously**.

* The tracial linear identities of this order hold, including the zero
  products, idempotence and $\sum Q_i=4I$.
* The moment matrix on words of length at most two is PSD.
* For every pair of endpoints $(0,r)$, the matrix
  $([0,b,r,d])_{b,d\in N_r}$ is PSD. This includes $K$, the case $r=0$.
* The matrix $T-K$, with $T_{b,d}=[0,b,d]$ for $b,d\in H$, is PSD,
  and $3/h\le K_{1,1}\le1/9$.

For 1801 and 1933 the fifth-order certificates therefore give a strict
improvement. These limited moments do not establish realizability or
feasibility of a system with additional basis labels.

**Reconstruction.** Each seed gives a positive denominator and the
numerators of the four-letter variables $x$. Lower moments are
$[\,]=ph/12$, $[0]=h/3$, $[0,1]=1$ and
$[0,1,c]=r_c x/2$ on triangles. Use cyclic symmetry and the rules for
repeated and forbidden steps. The equations $Ex=b$ enforce completeness
through degree four. For a three-letter path with unequal endpoints one
uses the row equation for its endpoint pair. For equal endpoints one
uses the row sum of $K$. The shorter cases follow from the first two
rows of the system and the normalization.

**Moment matrix.** It suffices to check the Gram matrix of
$Q_a Q_{a+s}$, $a\in\mathbb F_p$, $s\in H$. Lower words are already
in their span in the sense of the moment matrix, by
$\sum_{s\in H}Q_a Q_{a+s}=3Q_a$ and $\sum_aQ_a=4I$.
The entry against $Q_{a+y}Q_{a+y+t}$ is $[s,0,y,y+t]$. Define
$X(v,u)=[1,0,v,v+u]$ for $v\in H\cup\{0\}$, $u\in H$.
A Fourier transform in $a$ gives the Hermitian blocks

$$
   F_j(s,t)=\sum_v \omega^{jsv} X(v,t/s),\qquad
   \omega=e^{2\pi i/p}.
$$

Scaling by $H$ merely permutes the indices. Thus seven blocks suffice,
one for zero and six for the nonzero cosets. The vector
$n_s=1-\omega^{js}$ satisfies $F_j n=0$, as the sums of $X(v,u)$
for fixed $v$ agree with those for fixed $v+u$. This identity is
also checked coefficientwise. Consequently positivity follows by checking
$F_j+\alpha n n^*$ for any convenient positive $\alpha$.

**Integer verification.** The checker uses rational cosine enclosures
and the same integer Cholesky residual test as the fifth-order verifier.
For nonzero endpoint pairs with zero row sum, adding $J/|N_r|$ tests
positivity on the orthogonal complement of the all-ones vector.
For the Fourier blocks take $a=2^{29}, c=2^{27}, m=\lfloor a/h\rfloor$
and $\alpha=m/a$. Round $aX$ to integers $Y$, and approximate
each component of every phase times $c$ to within one unit.
For the resulting integer approximation to $ac(F_j+\alpha nn^*)$,
the absolute row-sum error is at most
$2h((h+1)c+\max_u\sum_v |Y(v,u)|+4m)$.
All residual tests subtract the corresponding explicit error bound.

Run `python ks/multiplier_fourth_witness.py`, or append the desired primes.

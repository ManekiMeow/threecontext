# A uniform separation from zero and one

**Theorem 3.48az.** In any positive (10,10,10) realization the frame
operator S=2E has an eigenvalue satisfying

    1/1000000 < |s| < 999/1000.

This puts a lower bound on the magnitude of an eigenvalue inside the
gap of [note 127](127-rank-two.md), even if other eigenvalues approach
zero or the ambient dimension increases. It works over ℝ and ℂ with
no support symmetry. We use the notation of [note 132](132-small-spectrum.md)
and extend S by zero on the state. All decimals below are exact rationals.

## The spectrum if the interval is empty

Put u=.001 and η=u². Suppose each magnitude is at most η or at
least 1−u. On the eighteen unmarked positions there is a positive
value greater than .03 by [Theorem 3.48af](121-large-angle.md).
There must be a negative value of magnitude above η, since the sum
of the eighteen positions is nonpositive. Call these two values a,−b.
Their combined cost in p(s)=s²(3+s) is at least 6(1−u)², leaving
less than .012 for all other positions. In particular the other
sixteen unmarked values v_i have |v_i|≤η. Put v=∑v_i.

Each marked value −3+e_j has magnitude at least b, and
e=∑ e_j=b−a−v by the trace. Therefore e≤.012/(1−u)²<.013.
A second application gives e≤.012/(3−.013)²<1.36u.
Comparing p(a)+p(−b)≤6 at the opposite lower bound gives
a<1.001 and b<1.004. With A=a−1, B=b−1 the exact expansion is

    0 = 12B−9v + 6A²+A³−B³ + ∑(−6e_j²+e_j³) + ∑p(v_i).

All terms after 12B−9v together have modulus below 18u².
Consequently

    |B| ≤ .014u,      −u ≤ A ≤ .03u,      e ≤ 1.03u.               (1)

Here |v|≤.016u and A=B−e−v. These estimates include span 19,
where the marked list is empty.

## Using the same certificate away from its exact identities

We bound the loss of the same integer certificate as [note 127](127-rank-two.md).
The certificate can be evaluated at any assignment of the variables,
including one violating some rows. On the genuine realization use the
same assignment as in note 127 except for three trace variables as
specified below. The error bounds for the residual coefficients still
hold. They use probability and projection bounds independent of
dimension and the trace-one compressions of S², and our three replaced
variables still have modulus at most one in the code's normalization.
Thus in units of L=10²⁷ the weighted sum is at most

    −2779153997331657295470347155 / L < −2.779.

We show it is at least −2700u, a contradiction. All row and block
indices in the checker are zero-based. The routine `sections`
reconstructs the portions using new caps, words and radial constraints
and checks their positions against the full integer system.

## Three traces

Keep D unchanged, and assign

    Q̂=20,     Ĉ=(155/8−D)/2,     X̂=9/4.

For these replacements we have

    |Q−Q̂| ≤ 2.1u,     |C−Ĉ| ≤ 2.7u,     |X−X̂| ≤ .012u.

To see this take H equal to the Gram of the thirty events minus
identity. Relative to the reference spectrum in note 127, replace

    1 by 1+A/2,       0 by −B/2,       sixteen 1/2 by (1+v_i)/2,
    q copies of −1 by −1+e_j/2.

Here q is the dimension in excess of 19. By (1) the changes of the
second and fourth power sums have modulus at most 2.1u and 4.1u
respectively. Indeed the contributions from 1 cost at most 1.001u
and 2.004u, those from the marked entries at most 1.03u and 2.06u,
and the rest less than .009u for either sum. In the fifth power
sum the linear change is (5/2)(A+e)+(5/32)v, of modulus below .078u
since A+e=B−v. The remaining terms cost at most 6u² by Taylor's
formula, since the sum of squared shifts is less than .52u² and
|10h³|≤11 throughout the shifts. Use
tr H²=Q, tr H⁴=D+2C+Q/2−3/8 and tr H⁵=10X from [note 102](102-coupled-angles.md).

In particular 19.997≤Q≤20.003 holds for the genuine Q, enough for both
raw overlap inequalities in `d19.py`. The bound 0≤D≤68749/50000
holds in every dimension by [note 107](107-pair-gap.md). The checker
verifies every pure trace row and block at both ends of this interval
with the three substituted traces. Convexity suffices between the ends.
There is no mixed block involving those traces. For mixed scalar rows
charge the absolute value of each trace coefficient times the indicated
error, remembering that all four global variables are stored divided
by 32. The total cost in L units rounded up is **106u**.

The only other dimension-dependent tests in this version of
`whole.problem(involution=True)` are the local upper and lower frame
bounds in `coupled` and `rootwords`. The upper bounds are valid as
F≤2.001I on the state complement. We price the lower bounds together
with the cubic identities below.

## Caps, diagonals and radial inequalities

Write t_i=10p_i, δ_i=1−9p_i=‖Sg_i‖². Brackets include the sampled
degree or pair indicator, with no division by its frequency. All
roots are uniformly named, and the two orders of the other contexts
are equally likely.

For each changed cap slack A−B t_i write c=A/B. If the smaller degree
is one, put k=.45. If two, put k=.42 except for (2,7) up to order,
where the older 5/9 cap is already stronger. In all other cases put
k=0. We have

    t_i ≤ c + ku ≤ m=c+.005.

Indeed for z=1−u the remainder R_z of [note 121](121-large-angle.md)
has norm at most η. By its individual root estimate (5),

    δ_i ≥ (1−√15 η/2)/(1+3/(8z²))     for degree one,
    δ_i ≥ (1−√24 η)/(1+3/z²)          for degree two.

Substitute z=.999 and √15<4, √24<5 to get the stated constants.
The original caps and tangent constraints in `d19` were unchanged.

For each of the following losses, extract the factor u before taking
sums and maxima with the certificate multipliers.

* In `variance19` the cap slack times t_i costs at most k B m.
  The sector tests multiply by 10n q−9t_i≥0, with sector sizes n
  given by the two degrees and 11 minus their sum, and corresponding
  squared projection norms q summing to one. When the slack is
  negative, the sum of (10n q−9t_i)/(10n) over the three sectors
  is at most 1−.9c∑(1/n). Multiply this by k B and the largest
  multiplier times 10n. A missing duplicate sector can be
  assigned multiplier zero.
* In `coupled`, the product of two cap slacks costs at most
  k_i B_i A_j charged to i plus k_j B_j A_i charged to j. A cap
  slack times t_j costs k_i B_i m_j. In `rank_two.apply` charge
  k_i B_i for the plain slack and multiply by 1 or 1.12 respectively
  for its products with |G_ji|² and t_j.
* For these pair costs reorient each endpoint's charge to the first
  position using exchange of the two roots. For same-context pairs
  average the charges of the two orders of the other contexts and
  take the maximum conditional on the oriented degree. For different
  contexts take separate maxima for edges and nonedges and weight
  by d₁/10 and 1−d₁/10, since the first degree d₁ counts contacts
  into the sampled second context. Add the single-root charges and
  average the two orientations of each degree. On roots with k>0,
  divide this cost by 1−.9m>0 to obtain a cost per unit δ_i.
* On the eigenvalues of magnitude at least z, invert S, and use
  zero on the rest. The resulting operator T has norm at most 1/z
  and ‖S−S T S‖≤η. Thus |S_ji|≤√(δ_iδ_j)/z+η. For the diagonal
  tests set λ_i=⟨g_i,Sg_i⟩. The quantities 5(δ_i±λ_i) are bounded
  above by 10.1δ_i and below by −r uδ_i with r=16, since
  δ_i>1/2000 by [Theorem 3.2b](128-discrepancy.md).
  For the product with t_i multiply r by 1.12. For the product with
  the cap slack charge max(A r,10.1 B k) per unit δ_i. Each test
  appears on only one orientation, so divide the charge by two
  for unequal degrees. Add this to the preceding cost per unit δ_i,
  take a maximum over degrees, and use the mean deficit 1/10.
* For the radial inequalities write h=√(δ_iδ_j). The loss on
  100[δ_iδ_j−|S_ji|²] is bounded by the mean of

      100((1/z²−1)h²+2ηh/z+η²).

  Over distinct partners in one context the mean of h² is at most
  .01 by ∑δ_i²≥.1. Across contexts it is .01. Thus the mean of h
  is at most .1 in either arrangement. On the diagonal both means
  are at most .1. Hence the loss is at most 2.05u in each of the
  first two arrangements and 20.5u on the diagonal. Take the
  maximum multiplier per ordered profile, dividing by the orbit
  size since one radial test is used per orbit. These orbits are
  exactly those checked in `audit_rank_two.py`.

Together the cost is at most **972u** in L units.

## Words and lower frame tests

Use the ordered list W of 15 projection words of length at most
three from `rootwords.words(3)`, starting with the empty word,
and its first seven entries V. Adjacent equal projections have
been collapsed and a trailing A removed, since the reduced root
gᵢ′=g_i−√p_i ψ belongs to the range of A. Here A,B,C denote
the three reduced projections. The cubic equations for each
ordered degree d up to reversal are

    10[Re ⟨w gᵢ′,(S³−S)gᵢ′⟩]=0,        w∈W.

The two lower frame blocks for d are the matrices of 200(F−.75 I)
on the first three and first seven word columns, with the same
indicator and averaging. Pad to length 15 and sum the two PSD
multipliers RRᵀ. For both the cubic coefficients and the summed
matrix, assign half to d and half to the reversed degree with
B,C exchanged throughout the words. Do this also for d equal to
its reversal. Uniform sampling makes this exact. After dividing
by L write the resulting vector and PSD matrix as β_d,M_d and set

    B_d = (e₀ β_dᵀ + β_d e₀ᵀ)/2,

where e₀ is the first coordinate vector.

For a fixed unit eigenvector ξ of S off the state, let s be
its eigenvalue and λ=(3+s)/2>0. Put

    x_w = √(30/λ) ⟨ξ,w gᵢ′⟩.

Over the randomly named contexts and root, E|x₀|²=1 by ∑ Pᵢ=F.
For w nonempty, E|x_w|²≤1.001/2. Indeed summing the unscaled squares
over roots in A gives ‖A w† ξ‖². Drop all but the first two
projections applied to ξ, say Y followed by Z. The second is A
if the word has length one. Conditional on Y, the two distinct
choices of Z occur equally often, and

    ∑_{Z≠Y} ‖Z Y ξ‖² = ⟨Y ξ,(F−Y)Y ξ⟩ ≤ 1.001 ‖Y ξ‖².

Finally D(λ−1)x=0, where the seven rows of D(p) are indexed
by v∈V and have action

    (D(p)x)_v = p x_v − ∑_{w∈W, w nonempty, w[1:]=v} x_w.

This follows by applying F to v gᵢ′, with one projection acting
as identity.

For this eigenvector the negative of the weighted sum divided by uL
is bounded above by the expectation of the quadratic form with matrix

    λ/(30u) (−10(s³−s) B_d + 200(.75−λ)₊ M_d).

* At s=a≤1 this is a nonnegative multiple of B_d of coefficient
  at most 4/3. If a>1, the absolute coefficient is at most .041
  by (1). At s=−b it is below .010 and the sum of absolute
  coefficients on the v_i is below .009. Except for the first
  test at a≤1, use Cauchy and charge .060∑_w max_d |β_{d,w}|.
* At s=−3+e_j this is bounded above in PSD order by e_j/u times

      γ B_d + (5/2) M_d,       γ=(24−26e_j+9e_j²−e_j³)/6 ∈ [3.995,4].

  The sum of e_j/u is at most 1.03.

The file `wordbound.json` supplies two nonnegative diagonal vectors z
and one integer vector h_d of length seven for each ordered degree
per test. Take t=−1 for the marked test and t=1 for the positive one.
With K_d=h_d e₀ᵀ/100 + 4 D(t), the checker verifies

    diag(z) − U_d + D(p)ᵀ K_d + K_dᵀ D(p) ≥ 0

in PSD order at both ends of [−1,−1+.00052] and [1−.0005,1]
respectively. For the marked test U_d=γ B_d+(5/2)M_d
and both endpoints of γ are checked. For the positive test
U_d=(4/3)B_d. Affine interpolation covers p=λ−1 and the full ranges
of coefficients, using also nonnegativity of z for smaller positive
coefficients. The correction vanishes on x. Thus the loss per test is
at most z₀+1.001∑_{w≠0} z_w/2 before the marked factor 1.03,
by the second moments just proved. The
argument uses Hermitian quadratic forms and works for complex events.
The total word cost including the negative direction is at most
**1622u** in L units.

## Reproduction and consequence

Run with Python 3.10 or later, assertions enabled, from the repository root.

    python -S search/degree30/check_small_spectrum.py

It rebuilds the system and verifies the margin of note 127, then uses
only exact rational or integer arithmetic for the losses. The rounded
coefficients are 106, 972, 1622. Their sum 2700 gives the contradiction
since 2700/1000<2.779. ∎

Return now to the notation of [note 132](132-small-spectrum.md).
In its two exceptional dimensions with a≥1/√2, put u=1−a
as a variable, so u>.001 by this theorem. Equations (1)–(2) there
give e>.00099 since u≤e+e². Also

    Q ≤ 20−2u+u²/2 + u²/[(2−u)²(1+t)] < 20−2u+u² < 19.998001,

using .001<u<.3. This separates these spectra from Q=20. The rest
of the two-parameter family remains open.

## A quantitative rank bound

At least three eigenvalues have magnitude greater than η=1/1000000.
In span 19 one eigenvalue can be required to satisfy **η<|s|≤1/√2**.

Indeed there is a positive eigenvalue greater than .03, and an
unmarked negative magnitude at least .03/17. If q≥1 any marked
position supplies a third. In span 19, suppose the narrower interval
is empty. There is then at least one of each sign above 1/√2 in
magnitude. Two of each already exceed the total cost six. A single
positive against two or more negatives would have magnitude at
least √2−15η by trace zero, impossible. A single negative against
two or more positives would have magnitude above 1.41. Together
their cost exceeds (1.41)²(3−1.41)+3+1/√2>6.

Thus just two magnitudes exceed η. They differ by at most 16η.
By the theorem one is below .999, so both are below .9991.
Their combined cost is at most 6(.9991)², and the rest cost at
most 16η²(3+η), a contradiction. This also proves the rank
statement in span 19 if just two magnitudes exceed η, using the
same last argument with the theorem. ∎

# Limits of shared projector products

**The shared path conjecture fails on both routes.** The
[question](../shared_paths.md) was whether a single fourth-order table
passing every [path matrix test](../dimension_paths.md) at the cover
dimension forces a colouring. This includes all pairs of endpoints
chosen from vertex projections, the identity and unused projections
of arbitrary cliques. Both constructions below pass the test. Every
allowed contact has positive second moment.

| Construction | Cover size | Contact transversals | Minimum hit score at each contact |
|---|---:|---|---:|
| [Hermitian unital](unital.md) | $n$ | None | $1/2$ |
| [Six sectors](route_b_lift.md) | $6n$ | All miss one common basis | At most $2/3$ |

Here $n=2^{\lceil6\log_2(q+1)\rceil}q^2(q^2-q+1)$ for any sufficiently
large odd prime power $q$. A colouring would require score one at some
contact. The gaps persist as $q$ grows. The construction is asymptotic
and the proof gives no explicit numerical cutoff.

The key move is to give induced four-cycles negative trace and balance
them against cycles with a contact diagonal. The shared table also has
to pass the positive semidefinite tests at *both* opposite pairs. The
polarity of the unital controls those two descriptions of the same
cycle. An expansion estimate then handles all the incomplete cliques.

**[Genuine KS examples](../four64/README.md) now exist on both routes.** In the first table an allowed
contact of second moment $p$ has alternating fourth moment asymptotic to
$2\delta p$ for fixed $\delta>0$. Rays would require $p^2$. Two further
tests worth separating are the rank bound of two on each real path
matrix between rays and positivity of a joint Gram matrix on all ordered
two-letter words. Neither was a condition of the conjecture.

The [rank-constrained question](../rank_paths/README.md) adds the
repeat and rank conditions simultaneously. Its colouring implication
fails even for the genuine examples.

## Independent finite calculations

* [Sixth powers](multiplier.md) at 1801 and 3457 give rational witnesses
  for all vertex endpoints, all full-basis identities and the repeated-vertex
  identities of rays. They also pass specified incomplete-clique tests,
  including any two residual endpoints with total deleted size at most
  82 and 256 respectively. The real path ranks at contacts are 57 and
  129, well above the ray bound of two. Other residual pairs remain untested. The
  [fifth-order obstruction](../multiplier_fifth.md) excludes actual
  projections at 1801.
* [Parity tables](parity_paths_check.md) at 2376 and 4576 pass every
  vertex-endpoint and full-basis test. Both [fail an incomplete-clique
  test](parity_paths_gap.md) by an explicit negative rational value.
  Thus checking only complete bases would have missed a real constraint.

## Checks

Run from the repository root with Python 3.10 or later and NumPy.
Keep assertions enabled. The last three commands verify the supplementary
tables. The first checks incidence counts on representative secants at
$q=3,5,7,11$. The second exhausts all $6^4$ sector choices for the
Route B construction. The general positivity argument in the
[proof](unital.md) is mathematical and requires human review.

~~~sh
python3 -I ks/shared/check_geometry.py
python3 -I ks/shared/route_b_lift.py
OPENBLAS_NUM_THREADS=1 python3 ks/shared/verify_ray.py 1801 3457
python3 -I ks/shared/parity_paths_check.py
python3 -I ks/shared/parity_paths_gap.py
~~~

The numerical search in [lift.py](lift.py), [rays.py](rays.py) and
[integer_seed.py](integer_seed.py) optionally uses SciPy. Verification
of the rational tables uses exact integer or rational checks. In the
large integer Gram tests, floating-point calculations only propose
factors. See [the multiplier note](multiplier.md) for the residual test
and overflow bounds.

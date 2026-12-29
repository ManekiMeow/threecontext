# A strict upper bound on the total degree

**Theorem 3.93m.** In any (10,10,10) realization over ℝ or ℂ in
any dimension, every event sees **at most nine** events in the
two other contexts combined. This holds in every triangle-free
tripartite supergraph of the support on the same vertices.

## Excluding (7,3)

No event x of a (10,10,10) GHZ realization can see seven members
of B and three of C. This applies to every triangle-free tripartite
supergraph of the support. No minimum on the other degrees is assumed.

Write D=N_C(x), U=B∖N_B(x), so every B-neighbour of D lies in U.
Use the notation of [the middle Hall inequalities](32-middle-hall.md)
and write z=|f_x|²=9p_x>3/44 by
[Theorem 3.94a](19-small-probabilities.md).
We consider both orientations of the zero rectangle

    m=3,  X=∑_D f_j,      Y=∑_U f_i,       d=|X|²,  u=|Y|²,
    m=7,  X′=ψ−Y,          Y′=ψ−X,          d′=9−u,   u′=9−d.

In either orientation [f_x,X]=z and [f_x,Y]=0, dropping the
primes, as x sees only D in C and only B∖U in B. For any real q,
expand |P(X+Y)−qψ−(1−q)f_x|² ≥ 0 and use contraction on X−Y to get

    4c ≥ 2q(d+u)−9q²+(1−q)²z−(u−d).

For i in U put Z_i = V_i−(aψ+bX)/m where b>0, with V_i as in
the middle Hall proof. Then

    m ∑|Z_i|² = 9a²+(2ab+b²−2b)d+(m−6a)u−4bc
               ≥ κd+εz.

Here the lower bound is used with two choices.

* For m=3 take κ=0 and ε=(2−a−b)². Indeed Π_C f_x is supported
  on D, whose members are orthogonal to ψ−Y. Thus [f_x,Π_C Y]=z
  and [f_x,∑V_i]=2z. Now m ∑|Z_i|² ≥ |∑Z_i|² ≥ (2−a−b)²z.
* For m=7 take ε=0 and κ=min_{1≤k≤7} (7−(a+b)k)²/(7k) over
  integer k. This follows by the same Bessel argument as in
  the middle Hall proof, since [Z_i,f_j]=[f_i,f_j]−(a+b)t_j/m
  on allowed edges ij to D.

Consequently

    0 ≤ 9a²+9bq² + (2ab+b²−3b−2bq−κ)d + (m−6a+b−2bq)u
        − (3/44)(b(1−q)²+ε).

Use (a,b,q)=(3/5,9/10,18/35) for m=3 and (23/14,1,3/2)
for m=7, the latter giving κ=169/4116 at k=3. In the original
d,u coordinates the two inequalities read

    0 ≤ 5768211/1078000 − 243d/140 − 219u/350,
    0 ≤ −904833/60368 + 34d/7 + 7225u/4116.

Multiply the first by 14/5 and add the second. Since d≥2
and u≤3 by the probability cap, this gives

    0 ≤ −235947/37730000 − d/350 + 1721u/514500 ≤ −72927/37730000,

a contradiction. ∎

## All degrees

A [perfect matching between B and C](04-support-structure.md)
already gives total degree at most ten, since x sees at most
one endpoint of each matched edge. It sees at least one event
on each side by the state sums. If it sees r and 10−r events,
their product is a zero rectangle. Combining the (7,3) case
with the [middle Hall](32-middle-hall.md) and
[two-row](33-two-hall.md) inequalities leaves
only (9,1) up to order for total degree ten. This would force the
unique C-neighbour to have only one B-neighbour as well. Both
single-neighbour steps hold in the actual support, as excluded
by [Proposition 3.116b](20-single-neighbour.md). Thus even in a
triangle-free supergraph every total degree is at most nine.

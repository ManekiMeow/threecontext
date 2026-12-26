# Strict Hall expansion for pairs

**Theorem 3.93l.** If C is a positive ten-event context in a
three-context GHZ realization, every two events of C together
have at least three neighbours in B. Contexts A and B may have
arbitrary sizes. The conclusion holds over ℝ and ℂ, in every
dimension, and survives adding allowed edges.

In particular, between two ten-event contexts there is no 2 × 8
or 8 × 2 zero rectangle. If an event of C has just one B-neighbour,
each other C-event sees at least two B-events outside that singleton.

## 1. The local pattern

Use the notation of [the middle Hall inequalities](32-middle-hall.md).
Suppose the B-neighbours of two C-events D lie in a two-set U of B.
Write

    [v,w] = 9 Re ⟨v,w⟩,    t_i = |f_i|² = [ψ,f_i] = 9p_i,
    X = ∑_{i in D} f_i,    Y = ∑_{j in U} f_j,    P = Π_A,
    d = |X|²,              u = |Y|²,              c = [PX,PY].

For an event i of B or C, set V_i = 2(P + Π_other)f_i − f_i,
where the other context is C or B, respectively. Triangle freedom
gives |V_i|²=t_i and [ψ,V_i]=3t_i, so t_i ≤ 1 and t_i=1 forces
V_i=ψ/3. Thus 1 ≤ d ≤ u ≤ 2 by the eight remaining events of C
and [X,Y]=d.

Every event has a neighbour in each other context by the state
sum. At most one C-event can have just one B-neighbour by
[Proposition 3.83(d)](13-pair-reduction.md). If all four D–U
edges are present, c=0 by triangle freedom. Then

    0 = 4c ≥ (d+u)²/9 − (u−d) ≥ (2−u)(5−u)/9 ≥ 0,

using the projection estimate (1) of the middle Hall proof.
This forces u=2. Both U-events have V_j=ψ/3, contrary to
∑_{j in U}[V_j,X]=d+2c=d>0, since the sum would equal 2d/3.

The remaining pattern has three edges. Denote the two C-vectors
by x,y and the two B-vectors by b,e, with x,b the missing edge.
The state sums give [x,e]=|x|² and [y,b+e]=|y|². The other three
pairs have no common A-neighbour, so

    [x,Pb]=c,     [x,Pe]=[y,Pb]=[y,Pe]=0.

## 2. A lower bound from the eight remaining events

Let W be the sum of V_i over C outside D. Summing over all of C
gives 3ψ, so

    W = 3ψ − 2(P+Π_B)X + X,
    [W,Y] = 3u − d − 2c,    [W,ψ−Y] = 3(9−u) − 2d + 2c.

Put H=(11ψ−2Y)/4. Completing the square gives

    0 ≤ 8 ∑_{i in C outside D} |V_i − H/8|²
      = 8(9−d) − 2[W,H] + |H|²
      = (120d + 8u − 32c − 135)/16.                            (1)

## 3. An opposite bound from the two local columns

Let G be the real Gram matrix for [ , ] of

    ψ, x, y, b, e, Pb, Pe, Π_C b, Π_C e.

The following integer matrix M is positive definite.

```
   465   243  -574  1148  1186 -2150 -2528  -956 -1191
   243  3398  2694  -207   304   496  -510 -2111 -4106
  -574  2694  3722 -1750 -2444  3143  5040 -1397  -703
  1148  -207 -1750  3668  1961 -7249 -4669 -3656  -532
  1186   304 -2444  1961  4818 -3086 -9522   541 -5298
 -2150   496  3143 -7249 -3086 14498  7755  7752     0
 -2528  -510  5040 -4669 -9522  7755 19044     0 10025
  -956 -2111 -1397 -3656   541  7752     0  7312    -9
 -1191 -4106  -703  -532 -5298     0 10025    -9 10596
```

Its successive leading principal minors are

    465, 1521021, 415350958, 13317849774, 48703981982,
    231805836711, 706150766212, 997674676656, 1647406022208.

Using the identities of §1, projection self-adjointness and
idempotence, and [Pb,Π_C b]=[Pe,Π_C e]=0 by triangle freedom,
direct multiplication gives

    0 < tr(MG) = 31(135 − 120d − 8u + 32c).

Here G is positive semidefinite and nonzero since |ψ|²=9.
This contradicts (1). ∎

The [integer checker](../search/degree30/verify_two_hall.py)
verifies both identities coefficient by coefficient and the
nine minors, using only the Python standard library.

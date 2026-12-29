# A norm inequality for a set of rows confined to a set of columns

**Theorem 3.93k (middle Hall inequalities).** In any pair B,C
of positive ten-event contexts in a three-context GHZ realization,
every subset of **four, five or six** events of C has strictly
more neighbours than its size in B. Equivalently, there is no
4 × 6, 5 × 5 or 6 × 4 zero rectangle between B and C. This holds
over ℝ and ℂ, in every dimension, with arbitrary third context A.
The same is true after adding allowed edges in a triangle-free
tripartite supergraph.

In particular no event seeing ten neighbours in B and C together
can have four or more on each side. This removes the minimum degree
assumptions of [3.93h](29-five-neighbours.md) in the ten-by-ten
case and of [3.93i](30-six-four.md) for a (6,4) event.
The proof below uses no computation or enumeration.

## 1. A local estimate

Take a subset D of C whose B-neighbours all lie in a set U of m
events of B. For this estimate the context sizes and |D| are arbitrary.
Use the state-weighted vectors f_i with sum ψ in each context and

    [v,w] = 9 Re ⟨v,w⟩,   |v|² = [v,v],   t_i = |f_i|² = [ψ,f_i] = 9p_i.

Thus |ψ|²=9. Put

    X = ∑_{j in D} f_j,    Y = ∑_{i in U} f_i,
    d = |X|²,              u = |Y|²,          s = d+u.

We have [X,Y]=d since X is orthogonal to the B-events outside U.
For P the orthogonal projection onto the span of A, put c=[PX,PY].
By projecting X+Y onto the state and using contraction on X−Y,

    4c = |P(X+Y)|² − |P(X−Y)|² ≥ s²/9 − (u−d).                 (1)

For each i in U let

    V_i = 2(P + Π_C)f_i − f_i,

where Π_C projects onto the span of C. Triangle freedom makes
P f_i and Π_C f_i orthogonal. Expanding the norm and using the
context sums gives

    |V_i|² = t_i,      [V_i,ψ] = 3t_i,     ∑_{i in U}[V_i,X] = d+2c.

For every allowed edge ij from U to D we also have

    [V_i,f_j] = [f_i,f_j],

since i,j have no common A-neighbour. This remains true when an
allowed overlap vanishes.

Choose a real parameter a and put Z_i = V_i − (X+aψ)/m. Expanding
and applying (1) gives

    m ∑_{i in U}|Z_i|²
       = 9a² + (2a−1)d + (m−6a)u − 4c
       ≤ 9a² + (2a−2)d + (m+1−6a)u − s²/9.                    (2)

The crucial lower bound uses the integer degree k_j of each j in
D into U. It is positive by the state sum. We have

    ∑_{i adjacent to j}[Z_i,f_j] = (1−(1+a)k_j/m)t_j.

For each i use Bessel on the orthogonal f_j adjacent to i in D.
Sum over i, then apply Cauchy–Schwarz to the k_j summands for each
j. This yields

    m ∑_{i in U}|Z_i|² ≥ ∑_{j in D} t_j (m−(1+a)k_j)²/(m k_j) ≥ κ d,

    κ = min_{1≤k≤m, k integer} (m−(1+a)k)²/(m k).

All projections here are on the original Hilbert space, with real
parts taken afterwards. Combining with (2),

    0 ≤ 9a² + (2a−2−κ)d + (m+1−6a)u − s²/9.                    (3)

## 2. Complementary applications

Now |B|=|C|=10 and |D|=|U|=m. If D has fewer than m neighbours,
pad U arbitrarily to size m. The B-events outside U see only
C-events outside D. Thus (3) also holds for

    m′ = 10−m,     d′ = 9−u,     u′ = 9−d,     s′ = 18−s.

**Five rows.** Set m=5 and a=1. The minimum κ=1/15 is positive
because equality to zero would require the noninteger degree 5/2.
Hence

    s²/9 ≤ 9−d/15 < 9.

This forces s<9 and, by the complementary application, 18−s<9,
a contradiction.

**Four and six rows.** For any real b we can replace −s²/9 in (3)
by the larger expression (b²−2bs)/9. Use the following two choices.

| m | a | κ | b | Result |
|---|---|---|---|---|
| 4 | 3/4 | 1/32 | 27/4 | 0 ≤ 81/8 − 65d/32 − u |
| 6 | 4/3 | 1/18 | 45/4 | 0 ≤ 481/16 − 17d′/9 − 7u′/2 |

The minimizing integer degrees are two and three respectively.
Twice the first inequality plus the second gives

    0 ≤ 29/16 − 9d/16 − u/9 ≤ −5/24,

since d,u ≥ 3 by the cap t_i ≤ 1 on each of the six events
outside either four-set. This proves both cases. ∎

## 3. Application to the minimum degree conjecture

In a (10,10,10) support with all side degrees at least three, a
degree of seven or more would force at least two identical
neighbourhoods by the [contraction argument](04-support-structure.md).
By [Theorem 3.93f](25-projected-pairs.md#6-forcing-total-degree-ten)
an event has total degree ten. Its two neighbourhoods would give
one of the three forbidden zero rectangles. This proves
[Theorem 3.93j](30-six-four.md#5-the-minimum-degree-conclusion)
using only one previously certified global estimate, with an
analytic argument for every tight rectangle that occurs here.

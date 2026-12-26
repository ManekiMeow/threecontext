# A short independent verification of the subcubic exclusion

**Second proof of Theorem 3.22e (integer certificates).** If two
positive ten-event contexts in a three-context GHZ realization are
called A,B, some vertex of their nonorthogonality graph has degree at
least four. The third context C has arbitrary size. All dimensions
and both real and complex rays are covered.

Suppose all degrees on both sides are at most three. The analytic
[cubic exclusion](95-cubic-analytic.md) handles the regular case. We give nine
integer inequalities for the other cases, grouping by the degrees
around one vertex. No list of incidence graphs is needed. The only
preliminaries are the probability cap and absence of identical
neighbourhoods proved in §1 of the cubic exclusion.

## 1. Weights and degree counts

Use p for probabilities, w=9p and ℓ for the number of degree-one
events on a side. On each side ∑w=9 and 0<w≤1.

If x sees just y, rephase to make the state coefficients positive.
Then ⟨y,x⟩=√(p_x/p_y). Let P project onto the context of x and Q onto C.
The unit vector V=2Py+2Qy−y of §1 of the cubic exclusion has state
coefficient 3√p_y and ⟨x,V⟩=⟨x,y⟩ by triangle freedom. Project away
the state and apply Cauchy–Schwarz. This gives

    p_x/(1−p_x) ≤ p_y(1−9p_y)/(1−3p_y)² ≤ 1/24,

where the last step uses (1−3p_y)²−24p_y(1−9p_y)=(1−15p_y)².
Thus w_x≤9/25. If x has degree two, its two neighbours carry total
probability α≤2/9. Split the state into the sum over those neighbours,
the sum over the neighbours in C and the remainder. These three
vectors are orthogonal by triangle freedom and their inner products
with x are √p_x, √p_x, −√p_x. Hence

    1/p_x ≥ 1/α+4/(1−α) ≥ 135/14,     w_x ≤ 14/15.

Since ∑(1−w)=1, ℓ≤1. Put D=30−|E|, where E is the edge set.
Positivity forces every degree to be positive, so the numbers of
vertices of degrees one, two, three on either side are

    P = (ℓ, D−2ℓ, 10−D+ℓ).                                 (1)

If ℓ=1 on either side, 16/25+(D−2)/15≤1 gives D≤7.
For leafless sides D≤10. Write R for the number of four-cycles.
The tests are

| Leaves on A,B up to exchange | D | R | Tests |
|---|---|---|---:|
| 0,0 | 3–10 | unrestricted | 1 |
| 0,1 | 2–7 | unrestricted | 1 |
| 1,1 | 2–7 | unrestricted | 1 |
| 0,0 | 2 | 0 or ≥1 | 2 |
| 0,0 | 1 | 0, 1, 2 or ≥3 | 4 |

## 2. Two energies

Use an ordered choice X,Y of the two sides. With columns of X,Y
given by the unit event vectors, put

    F=X†(2Π_C−I)Y,      g_xy=Re(F_xy)√(p_y/p_x).

Then ∑_y g_xy=1, ∑_{y∼x} g_xy=−1, and w_x g_xy=w_y g_yx.
Indeed the reflection fixes the state, and on an incidence the
projected term vanishes by triangle freedom. For every set S in Y,

    ∑_{x in X} w_x (∑_{y in S} g_xy)² ≤ ∑_{y in S} w_y         (2)

by contraction. We use just the singletons and the neighbourhoods
of individual vertices of X. These tests are applied with both
orientations, averaging them if the leaf counts agree.

## 3. Grouping by the local degrees

Label a vertex by its side and the sorted list t of degrees of its
neighbours. Its degree d is the length of t. For a root x, group 0
is x alone. Each other vertex v on its side is put in group i=(f,j)
according to its degree f and the number j of neighbours it shares
with x. Write m_i for the group size, with m_0=1 and f_0=d.
The bounds on the labels and sizes are

    0 ≤ j ≤ min(f,d)−1_{f=d},
    ∑_{i>0} m_i j_i = ∑_{e in t}(e−1),
    ∑_{i with f_i=f} m_i = P_f,                              (3)

counting the root in the last line. The first uses distinct
neighbourhoods. The second counts two-step paths from the root.

A root profile in the first three tests is just its label.
In the last six tests refine the label by retaining the sizes
m_i in (3). For each profile write n=∑ w_x and M_i=∑ w_x m_i,
summed over its roots. Set M_0=n. The M_i satisfy the weighted
last equation of (3). In the refined cases M_i=m_i n.

In a test with D in an interval [a,b], let V=Dn for each profile.
For linearity keep just a n≤V≤b n and ∑V=9D on each side.
Every occurrence of P_f n in the equations uses (1) with n,V in
place of 1,D. On each side ∑n=9. For degrees 1,2,3 the totals of
n are bounded by P_f times the respective caps 9/25,14/15,1.
For each e the sum ∑ n t_e, with t_e the multiplicity of e in t,
is at most e times the opposite degree count Q_e, by w_x≤1.

For one column y in Y put c_i=|N(y)∩group i|. Its degree e=∑c_i
is at most three and its label consists of the f_i with
multiplicities c_i, together with the side. Use every distribution
respecting the size bounds in (3) and the available degree counts,
using maxima over D in an interval. If c_0=1, e must occur in t
and no other group with j=0 can occur in the column. If c_0=0,
no group with j=f can occur. The number of simple three-step
paths from x to y is

    L=∑_{i>0} c_i (j_i−c_0),

by choosing the penultimate vertex and a common neighbour other than y.

## 4. Local constraints and matching

For each profile and column shape c introduce the three sums

    u_c=∑ w_x,        z_c=∑ w_x g_xy,        a_c=∑ w_x g_xy²

over the corresponding ordered pairs. Impose

    ∑_{c of degree e} u_c = Q_e n,     ∑_{c of degree e} c_0 u_c = t_e n,
    ∑ c_i u_c = f_i M_i,              ∑ c_0 c_i u_c = j_i M_i   (i>0),
    ∑ z_c = n,                        ∑ c_0 z_c = −n.

Match the two orientations of z by the labels of both endpoints,
c_0 and L, using w_x g_xy=w_y g_yx. For each group i sum
w_x(∑_{y∼v}g_xy)² over profile roots x and group members v to
obtain E_i. Cauchy–Schwarz gives two inequalities of order two,

    [ u_c  z_c ]  ⪰ 0,         [ M_i       ∑ c_i z_c ]  ⪰ 0.
    [ z_c  a_c ]               [ ∑ c_i z_c       E_i ]

By (2) summed over singletons, ∑ a_c for columns of a given label
is at most ∑ n for that label in the reverse orientation.
Summing (2) over neighbourhoods of all degree-f vertices in X gives

    ∑_{i with f_i=f} E_i ≤ ∑_{profiles in Y} n t_f,

where the left side also sums over profiles in X.

## 5. Repeated pairs in the last six tests

Here ℓ=0 on both sides and D is one or two. Any pair shares at
most two neighbours, so R counts the unordered same-side pairs
with two common neighbours on either side. A root belongs to
r=∑_{j_i=2} m_i four-cycles, and r≤min(R,binom(d,2)).
Indeed a pair of its neighbours cannot have a third common
neighbour, since their neighbourhoods would be identical.

For each refined profile and non-root groups i,l use

    N=m_i(m_l−1_{i=l})n,     M=∑ c_i(c_l−1_{i=l})u_c.

Count ordered pairs of distinct members with the root weights.
If X counts those sharing two neighbours, then N−M+X, M−2X
and X are the nonnegative counts for zero, one and two. The
first count vanishes if j_i+j_l>d. The last vanishes if
f_i=f_l=2. Use one variable X for both orders when i≠l.
The total B=2rn+∑_{i,l}X over ordered groups includes the pairs
involving the root and equals 2Rn.

Set T=2R. For an exact R keep B=Tn. For R≥b allow a scalar
T≥2b. In either case ∑B=9T across profiles. Finally

    0 ≤ T−∑ rn ≤ min(3,R),       ∑ rn ≥ 2b−min(3,b),

since T−∑rn is the sum of r over roots with weights 1−w_x,
whose sum is one. For the upper bound use three when R is
unknown, and in the last inequality set b=R for exact tests.

## 6. Integer replay

    python -S search/degree30/verify_subcubic.py
    python -S search/degree30/audit_subcubic.py

The [verifier](../search/degree30/verify_subcubic.py) and
[integer data](../search/degree30/subcubic.json.gz) use no other
project code. Each matrix (x,z;z,y) is tested as a Lorentz vector
(x+y,x−y,2z). The dual multipliers satisfy the same cone inequality,
so their inner products are nonnegative. Every primal variable is
bounded in modulus by 648. Indeed n≤9, D≤10, V,M_i,u_c≤90,
the energies are at most 27 by (2), and z_c²≤u_c a_c.
Also T≤30 and X≤9·9·8. For a weighted sum with constant C and
remaining coefficients a_i the verifier checks

    C+648∑|a_i| < 0

using only integers in all nine cases. This contradicts
nonnegativity and completes the proof. ∎

The [audit](../search/degree30/audit_subcubic.py) checks the linear
identities, counting bounds and local cones on nine synthetic signed
flows built from explicit lists. These are not quantum realizations.
The audit deliberately omits the upper bounds requiring contraction.
[Regeneration](../search/degree30/generate_subcubic.py) uses
Clarabel, NumPy and SciPy only to propose the integer multipliers.

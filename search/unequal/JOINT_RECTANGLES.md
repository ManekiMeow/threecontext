# Reverse degrees in rectangles

These optional constraints use the pair averages from [unequal.py](unequal.py).
They apply to real and complex GHZ realizations, including nonmaximal
supports. The base system sums over all reverse degrees in
`View.edge_totals`. The capacity cuts of [joint_middle.py](joint_middle.py)
test degrees in the other direction. Here we retain the degree of the
**middle event towards the second endpoint** as in
[the equal-size rectangles](../degree30/marginals.py), or both degrees
of the middle event. Only probabilities and counts enter.

## Two ways of choosing the same events

Write the ordered context sizes as \((a,b,c)\). Sum over ordered
triples \((i,z,w)\) with \(i\in A\) and distinct neighbors \(z,w\)
of \(i\). Take \(z\in B\) and \(w\in Y\), where \(Y=B\) or \(C\).
Write \(d=(d_B(i),d_C(i))\) and \(h=(d_A(z),d_C(z))\).
Use a nonnegative weight \(q\) equal to 1 or one of
\(10-9t_i,10-9t_z,10-9t_w\), where \(t_u=10p_u\) and \(p_u\le1/9\).

For a triple let \(m_J\) count further events \(j\) in
\(A\setminus\{i\}\), or alternatively in \(C\) when \(Y=B\).
The label \(J\) specifies this context and one of three adjacencies to
\((z,w)\), namely only the first, only the second, or both.

* Marking \(i,z\) first gives the sum of \(q\) for each \((d,h)\).
  Multiply the pair average by \(ab(d_Y(i)-[Y=B])\). For the weight at
  \(w\), use \(i,w\) first with \(a|Y|(d_B(i)-[Y=B])\).
* Marking \(i,j\) first gives the sum of \(q m_J\) for each \(d\).
  Let \(u,v\) be the sizes of the prescribed cells of \(z,w\) and let
  \(e=1\) if the cells coincide, zero otherwise. There are \(u(v-e)\)
  choices. For the weight at \(z\) sum its deficit over the first cell
  and multiply by \(v-e\), and analogously for \(w\). Cell mass is
  known from the diagonal of the pair Gram matrix. Multiply by
  \(a(a-1)\) or \(ac\) according to the context of \(j\).
* Marking \(z,w\) first gives the sum of \(q\) for each endpoint
  profile \(P\) by summing over the common cell in \(A\) and multiplying
  by \(b(|Y|-[Y=B])\). All \(m_J(P)\) are known, with one subtracted
  in the common cell in \(A\) to omit \(i\).

Each sum averages over the physical context orders compatible with the
sizes. Reordering the named contexts is a bijection of these orders.

## Two implementation choices

[The module](joint_rectangles.py) provides two independent calls on a
bank `s`. In `apply(s)` use the column \(v=((1_{d=D})_D,(m_J)_J)\).
All entries of \(\sum q vv^\top\succeq0\) are known by the three
counts above. This retains both degrees without extra variables.
`apply(s, "tip")` keeps just the weight at \(z\) and includes both
endpoint orders. `apply(s, "counts")` keeps only unit weights.

In `split(s)` introduce nonnegative masses \(X_{P,k}\) that divide
each endpoint profile's weight by \(k=[d_Y(i)\ge4]\). Require that
their sums agree with the first count by \((k,h)\), and that
\(\sum_P m_J(P) X_{P,k}\) agree with the second count by \((k,J)\).
One part per profile is eliminated by subtraction. A free coordinate
is the part divided by \(ab(|Y|-[Y=B])\), hence lies in \([0,10]\).
The default weight is the deficit at \(z\). The optional arguments
`cuts=None, both=True, weights=("z","i","count")` retain the exact
degree pair and run three scalar splits. There is no assertion of a
joint split for all three weights.

Run `python3 -B -S control_rectangles.py` with assertions enabled.
The check draws triples from H33 and its two unequal refinements,
compares each Gram entry to an independent sum and verifies the linear
splits with integers. These are necessary conditions only.

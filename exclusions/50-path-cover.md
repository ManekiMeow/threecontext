# Witnesses for a two-edge path

**Theorem 3.93aa (integer certificates).** Suppose d and e in a
positive ten-event context C have respective
neighbourhoods {1,2} and {2,3} in B. For **every** other row w in C,

    max_{j in {1,2,3}} [Π_A f_w, Π_A f_j] > 1/2000,

with A the third context and [v,w]=9 Re ⟨v,w⟩. Thus w has a common
actual A-neighbour with at least one of the three columns. In
particular no other row sees all three columns. There is no size
assumption on A or B, and the conclusion holds for any triangle-free
extension with the specified neighbourhoods, in every dimension
over ℝ or ℂ.

## 1. Adding a sum of unlisted neighbours

Use [the forest matrix](37-forest.md) on displayed rows starting
with d,e,w and on the three named columns. Formally give w all
three contacts, allowing a correction below. Let z be the sum of
the B-event vectors on its **other** neighbours. Keep z as one
extra vector, with no projection vectors of its own. It satisfies

    [ψ,z] = |z|²,       [z,Π_B f_i] = [z,f_i] for all displayed rows,
    [z,f_d] = [z,f_e] = [z,Π_A f_w] = 0,    [z,f_j] = 0 for j=1,2,3.

The third zero holds by triangle freedom on the unlisted contacts.
The vector z may vanish. Use the first two row equations as usual
and the additional equation

    t_w = [f_w,f₁+f₂+f₃+z].

For all further rows allow an arbitrary overlap with z and with
its A-side test, i.e. leave [Π_A f_i,z] free. As in the
[three-edge path proof](43-degree-two-path.md), all rows beyond
d,e may have common unlisted neighbours. Their B-projections
have unrestricted mutual inner products. When a named column
has all its neighbours displayed, one may use its column equation.

## 2. Selecting a certificate

Use the codes 1,2,4 for contacts with columns 1,2,3 and add
them for a subset. Consider the nonzero codes of the rows other
than d,e,w. Reversing the path exchanges 1 and 4.

* If any such row has code 7,3 or 6, take one, up to reversal.
* Otherwise the codes are in {1,2,4,5}. If three can be selected
  whose multiset, up to reversal, is **not** 124,125 or 255,
  take those three.

These two steps use no column equations. If neither applies there
are at most three nonzero codes. Indeed a fourth code added to
any of the three listed triples gives a triple outside the list,
also allowing reversal. Take all the nonzero codes and use the
three column equations. This gives 2+10 tests without and
1+3+7+3 with column equations.

## 3. Signed bound

The [integer data](../search/degree30/path_cover.json) give
positive definite matrices M for these 26 tests. By the calculation
in [§5 of the three-edge path proof](43-degree-two-path.md#5-a-signed-lower-bound-at-every-hole),
writing c_j=[Π_A f_w,Π_A f_j], one has

    tr(MG) = L D + ∑ q_j c_j,
    q_j = 2(M_{P_w,P_j}+M_{f_w,P_j}+M_{P_w,f_j}).

Here G is the actual Gram matrix, P_i=Π_A f_i, L>0 and D≤0 is
the forest expression for the displayed rows. Formal filling
leaves all actual overlaps unchanged, so both row and column
equations still hold. The three c_j are the only corrections.
The [checker](../search/degree30/verify_path_cover.py) verifies
q_j>0 and, writing M₀ for M with the state coordinate deleted,

    ∑ q_j c_j ≥ tr(MG) ≥ 9 det(M)/det(M₀) > (∑ q_j)/2000.

This proves the assertion. ∎

    python -S search/degree30/verify_path_cover.py

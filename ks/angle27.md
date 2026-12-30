# A contact of squared modulus below 2/27 in dimension 21

**Theorem (computer-assisted).** If the nonorthogonality graph of four orthonormal bases in dimension 21 is K₄-free, some edge xy satisfies

    0 < |⟨x,y⟩|² < 2/27.

This proof uses a rational linear certificate. It uses the elementary nine-event obstruction and does not require the 31-event lower bound.

## Scaling and the fourth basis

Put d=21 and q_e=9|⟨x,y⟩|² for an edge e=xy. Write θ_T for 27 times the real part of its triangle product as in [the global count](triangle_count.md). Suppose q_e≥a=2/3 for every edge. The common-neighbour projection argument gives q_e≤1. Every support into another basis has at most thirteen rays since each q is at least 2/3 and their sum is 9. There are also at least ten rays in each support. A size nine in the neighbourhood of a root would give a GHZ realization with a nine and the other sizes at most thirteen, impossible by [§5.17](../RESULTS.md#517-h33-nine-neighbour-supports-and-covariant-constructions).

For an edge e write h,j for the common-neighbour counts in the other two bases. A flag chooses one of these bases, of count k. For each of its k triangles let q=q_e, with t,u the scaled squares on the other two edges. Write

    G = ∑(t+u)/2     over that flag.

Expanding the edge in the selected basis gives

    ∑ θ_T = 3q,       G ≥ ∑ √(tu) ≥ 3√q,       k ≥ 3.

For its other flag use G′. The common-neighbour projection argument gives G+G′≤9−3√q, so h+j≤9. If k=3 the [three-neighbour inequality](../search/unequal/SIMPLEX.md) at the two endpoints, averaged after dropping the collision terms, gives 38G+33q≤144. In particular 114√q+33q≤144 implies q<.968.

For each triangle T put

    D_T = ∑ (h+j−k−3),

summing over the three edges, with k always the count in the basis of the opposite vertex. The three supports in the fourth basis have empty triple intersection. Their sizes sum to at least 30, and the sum of their three pair intersections is D_T+9. Hence the number δ_T of rays orthogonal to the triangle there satisfies 0≤δ_T≤D_T. Equation (3) of [the global count](triangle_count.md) gives, with m edges,

    4d²−2m + ∑_e (h+j)q_e/9 = ∑_T δ_T θ_T/27.

Since ∑_e q_e=54d, we conclude that the following cost is at most 66:

    [ ∑_e (2−(3+h+j)q_e/9) + ∑_T D_T min(0,θ_T)/27 ] / d.       (1)

## Keeping the phases in each triangle consistent

Phase e so its overlap is √q/3. In the expansion in its selected basis, the k complex terms after multiplication by 9 sum to 3√q. The term z for T has modulus √(tu) and real part θ_T/√q. Therefore

    9q+tu−6θ_T = |3√q−z|².

The absolute value on the right before squaring is at most k−1. It is also at most G−(t+u)/2 by AM–GM. Since G′≥3√q,

    6θ_T ≥ 9q+tu−(k−1)²,
    6θ_T ≥ 9q+tu−(9−(t+u)/2−6√q)²,         θ_T ≤ √(qtu).      (2)

The same θ_T occurs at all three flags. Additionally

    (t+u)/2+3√q+(h+j−1)a ≤ 9,     3√q ≤ √(tu)+k−1.            (3)

The first inequality uses the lower bound a for all the other terms of G+G′.

There is an extra phase constraint when k=4. It has a simple form here.

    ∑_T (2/27−θ_T)₊ ≤ (1/2) ∑_T (tu−2/3)₊.                  (4)

Indeed at most one θ_T can be below 2/27, since 4/27+2√q<3q throughout [2/3,1]. For any such T, the squared modulus of the sum of the three other expansion terms is at most three times the sum of their squared moduli, so

    9q+tu−6θ_T ≤ 3 ∑_{T′≠T} t′u′.

Now 9q+tu≥6+4/9, and on the right, each t′u′ is at most 2/3+(t′u′−2/3)₊. Rearrangement gives (4).

## Finite rational test

The checker [angle27.py](angle27.py) constructs necessary linear conditions on nonnegative weights. All multiplicities below are divided by d.

* Group edges by the sorted pair h≤j. Use q≤(9−(h+j)a)²/9 and q≤(9−ja)²/36 by the bounds on G,G′. If h=3, impose also q≤.968. Split each resulting interval using the cuts in cut_list, in units of .001. A flag label consists of the pair, interval and chosen count k. When h=j both flags have the same label.
* On an edge interval [L,U] use nonnegative endpoint weights with the given mean q. Their total q-weight over all edges is 54. For each flag label the triangle occurrences have to reproduce k times these weights, splitting the q of each occurrence on [L,U] by linear interpolation. The sum of θ for the same occurrences must be 3 times the corresponding q-weight. The code counts both flags in these equations, including when their labels coincide. It imposes the lower bounds on G, the upper bound on G+G′ and the three-neighbour inequality by summing over the relevant labels. Replacing √q by the chord through the endpoints only weakens the required inequalities. The edge cost in (1) is affine and unchanged.
* Group triangles by unordered triples of flag labels and the sign of θ, ordering equal labels arbitrarily. A count three forces θ>0 by (2). More generally use (2) at the lower endpoints to omit a negative sign if impossible, since both lower bounds increase in q,t,u. Omit a group entirely if this lower bound exceeds the upper bound at the upper endpoints. For each triple, tighten the three intervals using (3). For example (3) imposes tu≥(3√q−k+1)₊², so each mate is bounded below using the lower endpoint of q and the upper endpoint of its partner. The function `box` takes three passes, rounding bounds outwards. For the resulting box use a weight on each of its eight corners and a single nonnegative variable for the sum of |θ| in the group. The sign gives the correct linear contribution to (1).
* The validity of the corner variables follows by rounding q,t,u independently to the endpoints of their tightened intervals with their means preserved. This preserves separately affine expressions, including tu. The lower bounds in (2) are separately concave. For the second one, the square is subtracted and the coefficient of √q after expansion is positive. Thus the average of each corner lower bound is valid for θ. The upper bound on the left of (3) is also valid on average by concavity. For the absolute upper bound |θ|≤√(qtu) add the error

      ∑ (v−l)²/(32 l^(3/2))

  over the three intervals [l,v]. Indeed the chord for √q has error at most this individual amount by the second derivative, and the three factors are at most one. The script rounds square roots down to a multiple of 10⁻⁹ for every lower estimate and up for upper estimates. In particular 9−(t+u)/2−6√q is positive throughout the unit cube of interest.

* For each group containing a four-flag, take a variable equal to its sum of (2/27−θ_T)₊, divided by d. Require this to be at least the signed linear expression with the positive part omitted. When summing (4) by flag labels, use this same variable at each occurrence and use the corner weights on the right. The right side is separately convex, so rounding only increases this upper bound.

The two types of rows are equalities and upper bounds. The only nonzero right side is 54 for the mass equality. Every column has a cost from (1). For a positive integer scale S the checker adds to S times each cost the linear combination of rows in [the certificate](angle27.json.gz), with nonnegative multipliers on all upper bounds. It rounds every product down separately to an integer. Let L be the minimum of zero and these column floors, and z the multiplier on the mass equation.

The total of all variables is at most 850. Indeed m/d≤78, and there are at most 3m triangles since h+j≤9. Each triangle contributes one unit to its corner weights and at most one unit to the absolute phase variable and at most 29/27 to the additional variable from (4), before division by d. Therefore S times (1) is at least 850L−54z. The checker verifies this is strictly above 66S, a contradiction.

Run `python3 -B -S angle27.py` for the integer check. The optional `--generate` mode uses SciPy, NumPy and Clarabel to find candidate multipliers. ∎

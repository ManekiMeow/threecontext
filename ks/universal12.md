# A contact of squared modulus at most 1/12 in every dimension

**Theorem (computer-assisted).** In any four orthonormal bases with K₄-free nonorthogonality graph there is a contact xy with

    0 < |⟨x,y⟩|² ≤ 1/12.

More precisely, if all contacts have squared modulus at least 1/12, the number m of contacts exceeds 66d. In particular at least one row of a transition has exactly twelve contacts, each of squared modulus 1/12. If all rows have at most eleven contacts then the displayed upper bound is strict.

This is a computer-assisted theorem over the reals or complexes. It concerns Route A.

## A phase inequality for four common neighbours

Use the notation of [the triangle inequalities](angle27.md), now in arbitrary dimension, with a=3/4. Thus q_e=9|⟨x,y⟩|²∈[a,1] and θ_T is 27 times the real part of the triangle product. The common-neighbour counts of an edge satisfy 3≤h,j and h+j≤8. The flag bounds on G,G′ and (2)–(3) there hold with the new a. No dimension bound enters their proofs.

For a flag with k=4 we additionally have

    ∑_T (3/32−θ_T)₊ ≤ .54 ∑_T (t u−3/4)₊.                   (4)

Here the sums run over its four triangles and t,u are their other two scaled squares. In fact the coefficient .54 used in the verifier can be reduced
to .50. At most one θ_T is below 3/32 since
2·(3/32)+2√q<3q throughout the interval. For such a triangle the
three other expansion terms have sum of squared moduli at most
3·(3/4) + ∑ (t′u′−3/4)₊. By Cauchy–Schwarz,

    9q+tu−6θ_T ≤ 3·[3·(3/4) + ∑ (t′u′−3/4)₊].

Now 9q≥9·(3/4) and tu≥9/16, giving (4).

## Separating all but one configuration

We prove m≥66d and determine the equality case. The cost is now

    ∑_e (1−11q_e/9) = m−66d.

Use the same interval and corner construction as in [the rational test](angle27.md), with cuts .790, .840 and .930. Take actual multiplicities, with no division by d. Drop the mass equation, the cost (1) there, and every use of the fourth-basis support sizes. The edge and triangle constraints are homogeneous.

For any triangle label group with a count four, add a nonnegative variable equal to the sum of (3/32−θ_T)₊ in that group. It is at least 3/32 times the group weight minus the signed sum of θ_T. Impose (4) by flag label with the same variable at each occurrence, using the corner weights on the right. This preserves validity because (tu−3/4)₊ is separately convex.

The function `raw` in [universal12.py](universal12.py) generates the conditions. Four columns need separate treatment. Call them A, C, R and T.

* A is the (3,3) edge at q=3/4. C is the (4,4) edge at q=1.
* R is the triangle corner with two A edges and one C edge. T is the sum of positive θ in its group.

The weights (1/3,1/8,1,3/4) on these columns give a zero-cost solution with no other columns, as checked exactly in `columns`. Drop the twelve inequality rows strictly slack on this vector. Then one may subtract any multiple of this vector, preserving both the remaining rows and the cost, if the four column weights are now allowed to be signed. Subtract the multiple making the R weight zero.

The occurrence rows for the respective A and C endpoints have coefficients 6 and 8 on those two edge columns. After eliminating R these determine the weights of A and C from all remaining columns. The phase row for A has coefficients 6·(3/4) on A and −2 on T, determining the weight of T. The checker substitutes these three equations into every remaining row and the cost. The new variables are exactly the nonnegative weights on all columns other than A, C, R and T.

If any new weight is positive, normalize their sum to one. The [certificate](universal12.json.gz) gives integer multipliers on all remaining rows, nonnegative on upper bounds. The checker adds these rows to the cost times 10¹⁰, rounding each product down separately. The minimum column floor minus the multiplier on normalization is 16760, which proves strict positivity of the cost. Run `python3 -B -S universal12.py` for the exact check.

Consequently any realization with m≤66d must use just the four indicated columns in the original proportions. The endpoint and corner weights were obtained by interpolation with nonnegative coefficients. It follows that every edge is of type A or C with the exact modulus stated, and every triangle has exactly two A edges and one C edge. The counts are 48d edges of type A and 18d of type C, from m=66d and ∑ q_e=54d.

## Excluding equality by counting pairs

Call C edges saturated. At a root x, all saturated neighbours are mutually orthogonal, since no triangle contains two saturated edges. Thus x has at most nine of them by Bessel. Their average count is exactly nine, so every root has nine.

Every support into another basis has size between ten and twelve. The upper bound is immediate. A nine would give a nine-event neighbourhood context opposite two contexts of size at most twelve, impossible by [§5.17](../RESULTS.md#517-h33-nine-neighbour-supports-and-covariant-constructions). If a support has size k, the number of saturated neighbours in it is 36−3k by summing q. Thus across the three other bases the nine split as (3,3,3) or (6,3,0) up to order.

Any two saturated neighbours y,w share exactly two neighbours within the neighbourhood of x. To see this, phase them to have overlap 1/3 with x. For xy let F be the projector onto all common neighbours. Equality in the common-neighbour bound gives

    Fy=Fx,     x+y=2Fx.

Indeed ⟨x,Fy⟩=2/3 and ⟨x,(I−F)y⟩=−1/3, so both Cauchy and AM–GM are equalities. Similarly for xw. Taking the product of x+y with w gives 1/3. In the expansion of 2Fx only the shared neighbours z contribute. For each of them ⟨z,w⟩=⟨z,x⟩ by the equality for xw. The contribution is 2|⟨z,x⟩|²=1/6, proving the assertion.

Take the two largest groups of saturated neighbours. Each shared neighbour for a pair across these groups lies in the third group of the neighbourhood, on an A edge from x. Any such z sees exactly three saturated neighbours of x. Indeed equality in Bessel gives x as one third of the sum of its phased saturated neighbours. Take the inner product with z. Each nonzero term in the sum equals ⟨z,x⟩ by the projection equality just proved, forcing exactly three such terms.

Thus z accounts for at most two pairs across the first two groups. For (3,3,3) the required 2·3·3=18 incidences exceed 2·8=16. For (6,3,0) the required 2·6·3=36 exceed 2·12=24. This excludes equality. ∎

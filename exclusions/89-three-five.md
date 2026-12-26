# Three reverse contacts leave three or four on the other side

**Theorem 3.116ae (integer certificates).** In a (10,10,10)
realization let x in C see only b in B, and b see three rows of C.
Then b sees **three or four** members of A. This holds over ℝ or
ℂ in all dimensions and in every triangle-free extension preserving
the stated contacts.

By [Theorem 3.116p](67-no-eight.md) the lower bound holds already
on the actual support. The upper bound of five follows from
[Proposition 3.116c](36-leaf.md). Suppose b sees five in A and put

    S = N_C(b) ∖ {x},     R = C ∖ ({x} ∪ S),
    J = N_A(b),           H = A ∖ J,             D = B ∖ {b}.

Thus S,R have sizes 2,7 and H,J have sizes 5,5. Join x to all of
H. Every row of R meets J, since otherwise one could add its edge
to b, contradicting [Theorem 3.116ab](86-four-shape.md). Each row
of S sees a proper subset of H by
[Proposition 3.14](04-support-structure.md).

Use §§2–6 of the [reverse-degree proof](51-reverse-limit.md)
with these two row groups, keeping the J-flags. Use the general
row bounds as in [Proposition 3.116h](54-four-four.md), with
no restrictions specific to four or five reverse contacts.
In particular among the nine rows the individual lower bounds
are two in A and three in B, and every pair has private contacts
on either side. Keep the column cap seven into C and add the
reflected Bessel and difference-of-projections tests of
[Theorem 3.116l](63-four-balanced.md), which do not require any
particular size of J.

For a column write k for its number of contacts into S ∪ R.
For H its full C-degree is k+1. In the following order exclude
the presence of a column of the stated type and k by adding
the corresponding count minus one as a nonnegative form. Drop
each class after its exclusion.

    (D,1), (J,1), (H,1), (J,7), (D,7), (H,6), (J,6),
    (H,5), (D,5), (J,5), (H,2), (D,2), (J,2).

This leaves k in {3,4} on H and J, and {3,4,6} on D. The final
certificate uses just the remaining classes and gives a strict
contradiction. ∎

In a maximal extension, H is exactly the A-neighbourhood of x.
Thus a singleton seeing just five on its other side necessarily
has reverse degree two by [Theorem 3.116ab](86-four-shape.md).

## Verification

    python -S search/degree30/verify_three_five.py

The [checker](../search/degree30/verify_three_five.py) uses
[fourteen integer certificates](../search/degree30/three_five.json.gz).
Each upper bound in §6 of the reverse-degree proof is strictly
negative. All projections precede taking real parts.

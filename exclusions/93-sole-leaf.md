# The case of a singleton as the only low event

Call an event **low** if it sees at most two events on at
least one side. Use the notation of [Theorem 3.116ag](92-leaf-caps.md).

**Theorem 3.116ah (integer certificates).** Suppose x in C sees
only b in B in a (10,10,10) realization.

1. In any triangle-free extension retaining this singleton,
   including the original support, **an A-event seeing six in C
   sees exactly two in B**.
2. Suppose the extension is maximal and x is the only low event.
   Then b sees three in C and h=|N_A(x)| is six or seven.
   All ten B-columns and all J-columns see **three or four** in C.
   If h=6 this also holds for all H-columns. If h=7, an H-column
   can also see five in C, but then meets S.

This holds in every dimension over ℝ or ℂ. In particular with a
unique low singleton, the C–B pair has 30–39 edges, and the C–A
pair has at least 33 edges for h=6 and at least 34 for h=7.
Indeed b has reverse degree three, and each nonleaf row sees
at least three on each side.

## 1. Six contacts

Complete x and b as in §1 of Theorem 3.116ag. By that theorem
the only cases to check have n=1 and h=6 or 7. Repeat its
marked-column test for a column of C-degree six with |W|=3.
Impose the bounds there, including the cap five for D, the
exclusion of a full-six H-column missing S for h=6, the cap four
in A for the one row in S, and the requirement for h=7 that
every R-row meets H. The five tests are

    (h,type,a) = (6,J,0), (7,J,0), (6,H,1), (7,H,0), (7,H,1).

All give contradictions. Thus only two compatible columns
remain. The lower bound two holds already on the actual support
by [Theorem 3.116ad](88-converging.md). Undoing the completions
cannot remove a C-contact of a column that already had six.

## 2. Five contacts under the uniqueness assumption

Since b is not low, n=2. By [Theorem 3.116ae](89-three-five.md)
and maximality, h is six or seven. Every A- and B-column has
C-degree three to five by part 1 and Theorem 3.116ag. Repeat
the marked-column test for full C-degree **five**, taking
k=5−1_{α in H}. Now W is precisely the opposite neighbourhood
by maximality, so

    3 ≤ |W| ≤ 4.

Every missed row must meet W, again by maximality. Count b
when α belongs to J. For h=7 and α in D, require W to meet H
as x misses α.

For h=6 include the bounds from [Theorem 3.116af](91-three-six.md)
on the two row groups, the number of H-columns missing or
containing both S-rows, and D-columns of degree five. For h=7
use Theorem 3.116ag, including that every row meets H. The checker
allows redundant k=5 profiles in H in this latter case.
Apply the total degree bound nine for rows in both systems.

The ten tests exclude the following values of a=|N_S(α)|.

| h | D | J | H |
|---|---|---|---|
| 6 | 2 | 0 | 0,1,2 |
| 7 | 0,1,2 | 0 | 0 |

For h=6 the missing D cases a=0,1 are already excluded by
Theorem 3.116af. This proves part 2. ∎

## Verification

    python -S search/degree30/verify_sole_leaf.py

The [checker](../search/degree30/verify_sole_leaf.py) tests
[15 integer certificates](../search/degree30/sole_leaf.json.gz)
with the bounds of [§6 of the reverse-degree proof](51-reverse-limit.md).

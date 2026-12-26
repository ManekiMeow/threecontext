# A joint bound on the overlap and two fourth moments

**Theorem 3.48q.** In any positive (10,10,10) realization over ℝ or ℂ,
with D,C,Q as in [note 102](102-coupled-angles.md), put x=max(0,Q−20).
Then in every dimension

    D + C + Q ≤ 243/8 − 3 (x/√2)³/(1−√2 x).                       (1)

In particular D+C+Q ≤ 243/8. This linear bound is sharp for the
projection trace conditions alone at Q=20, using the example of
[Theorem 3.48f](100-angle-sharp.md). The point of the estimate is
that large D and large C compete for the same budget when Q is near
its upper end. The error term strengthens the bound for Q>20.

## A pair estimate

Use the notation of [Theorem 3.48l](106-spread.md). Put T=Q−39/2.
With n extra dimensions on the state complement W, use corrected
traces τ(E^k)=tr(E^k)−n(−3/2)^k. In particular

    τ(E²)=T,        τ(E³)=(3/2)(1/2−T).

If T≤1/2 then (1) follows from O=Q/2+3/8−D−C≥0. Suppose T>1/2
and choose one reduced projection P. Write m,M for the least and
greatest principal cosines of the other pair, q for its sum of
squared deviations from 1/2, and h=T/2−q. We will prove

    O_P + τ(E³)/3 ≥ h(2m−h) ≥ h³/(1−2h),    O_P=‖P E(I−P)‖²_F.    (2)

The spread inequality in Theorem 3.48l gives

    0 < T−1/2 ≤ 2(M−m)h,       M−m ≤ √(2q) ≤ 1/√2.

In particular h≥x/√2. Also h≤3/8 by [Corollary 3.48h](101-angle-all.md).
Since q≥(m−1/2)²+(M−1/2)², we have

    h ≤ m(1−m)−(M−1/2)² + h(M−m).

Completing the square in M gives m(1−h)−m² ≥ h/2−h²/4, whence

    2m−h ≥ 1−2h−√(1−4h+2h²) ≥ h²/(1−2h).

The last step follows by rationalization. This proves the second
inequality of (2) and in particular m>0.

## Accounting for the additional dimensions

On W the sum of the opposite projections minus I is
L=diag(K,−K′), where K is diagonal with the nine principal cosines
and K′=K⊕I_n. Write

    P = [ A   B   ],     t=tr A,      tr R=n+t,
        [ B†  I−R ]

    a=tr(KA),           y=tr(K′R)−n.

Since E=L+P−I/2, the trace identities in the proof of Theorem 3.48l
give h=a+y and τ(E³)/3=tr(K²A)−tr(K′²R)+n.
In particular y>0, because τ(E³)<0 and K′²≤K′. Expansion gives

    O_P + τ(E³)/3
        = 2 tr(K²A) − tr(KAKA) + n − tr(K′RK′R) + 2 tr(B K′ B† K).

Here O_P=tr(PL²)−tr(PLPL). The first trace is at least ma before
multiplication by two, and tr(KAKA)≤a² by positivity after conjugation
by √K. Next √K′ R √K′ is a positive contraction of trace n+y with
0<y≤h<1. Hence its squared trace moment is at most n+y², by concentrating
the eigenvalues on n ones, y and zeros.

Finally R has at least n unit eigenvalues since I−R is a compression
of the rank-nine P to dimension 9+n. Remove n such directions to write
R=R₀+R₁, with R₀ an orthogonal projection of rank n, R₀R₁=0 and
tr R₁=t. Thus tr(K′R₁)≥y. If t≤1 then

    B†B=R−R² ≥ (1−t)R₁,
    tr(B K′ B† K) ≥ m(1−t)y ≥ (m−a)y.

If t>1 the last bound follows from a≥mt>m and positivity.
Combining gives

    O_P + τ(E³)/3 ≥ 2ma−a²−y²+2(m−a)y = h(2m−h),

which proves (2). Summing over the three choices of P and using that
h³/(1−2h) is increasing on this range proves (1). ∎

This supplies a shorter proof of [Proposition 3.48m](106-spread.md)
and extends its commutator estimate to arbitrary dimension with
the corrected cubic trace.

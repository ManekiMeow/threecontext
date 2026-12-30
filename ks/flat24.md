# An analytic obstruction at dimension 24

**Theorem.** Four orthonormal bases in dimension 24 cannot have a K₄-free nonorthogonality graph with every nonzero cross overlap of modulus 1/√12.

Together with [the six-transition count](route_a_extensions.md), this proves **d ≥ 25 whenever each transition is flat on its own support**, even if different transitions use different moduli.

Each ray has twelve neighbours in each other basis. Any edge xy has exactly four common neighbours in each remaining basis. Indeed expansion in that basis requires at least ⌈√12⌉ = 4 summands. The two sets of common neighbours together are orthonormal by K₄-freeness. Their combined size is at most 12−√12 by the common-neighbour projection estimate of [the triangle count](triangle_count.md).

## A sum of projections is diagonal in the fourth basis

Fix one basis Z with the other three called X,Y,W. For z in Z let Π_X(z) be the projection onto its X-neighbours and write F_z = Π_X(z)+Π_Y(z)+Π_W(z). A pair of these projections has product trace 4, since the corresponding neighbourhood parts have 12·4 contacts of squared modulus 1/12. The trace of the triple product vanishes by K₄-freeness. Consequently

    tr F_z = 36,      tr F_z² = 60,       tr F_z³ = 108.

Writing E_z = F_z − (3/2)I gives tr E_z = tr E_z³ = 0 and tr E_z² = 6.

For z,z′ in Z, let r_X(z,z′) count common X-neighbours and put m_X = r_X−6. The diagonal entry of E_z at z′ equals (m_X+m_Y+m_W)/12. The entry at z is 3/2, so

    ∑_{z′≠z} (m_X+m_Y+m_W)² ≤ 540.                            (1)

We obtain the reverse inequality on averaging. Each ∑_{z′≠z} r_X = 132. For x in X and y in Y let h_Z(x,y) count their common Z-neighbours. There are 288 edges xy with h_Z = 4. On the other 288 pairs the mean of h_Z is eight, by counting all 24·12² paths. Thus

    (1/24) ∑_z ∑_{z′≠z} r_X r_Y
       = (1/24) ∑_{x,y} h_Z(x,y)(h_Z(x,y)−1)
       ≥ 12(4·3 + 8·7) = 816.

It follows that the average of ∑_{z′≠z} m_X m_Y is at least 816−12·132+36·23 = 60. Since

    (m_X+m_Y+m_W)² ≥ 3(m_X m_Y + m_Y m_W + m_W m_X),

the average left side of (1) is at least 3·3·60 = 540.

All inequalities are therefore equalities. In particular every F_z is diagonal in Z, m_X=m_Y=m_W for every pair, and h_Z(x,y)=8 on every nonedge across the two bases. This holds for all choices of bases. Write m(z,z′) for the common value. Then

    F_z z′ = (6+m(z,z′)) z′/4.

## The rays in each basis occur in antipodal pairs of supports

The three traces of E_z now give

    ∑_{z′} m(z,z′) = 0,    ∑_{z′} m(z,z′)² = 96,    ∑_{z′} m(z,z′)³ = 0.

The diagonal value is 6. Every row has exactly one −6. To see existence, a value −5 would mean that two orthogonal rays have exactly one common nonzero coordinate in another basis, impossible. If −6 is absent, every off-diagonal entry is at least −4. Off the diagonal the sum of m²(m+4) is 24, so the positive entries have total at most four, since each positive integer m satisfies m²(m+4) ≥ 5m. The negative entries then have total absolute value at most ten. The sum of squares is at most 4²+4·10 = 56, below the required 60. Uniqueness follows from 2·6² > 60. A value −6 means disjoint twelve-element supports, so the two rays have complementary supports in each other basis. Call this an antipodal pair.

For a pair of bases let A_XY denote their 0/1 contact matrix and S_XY = J−2A_XY. By the 4 and 8 counts,

    S_XY S_YW = 8 S_XW

for every three distinct bases. Therefore P = S_ZX S_XZ /64 is an orthogonal projection. Indeed, S_ZX S_XZ = S_ZY S_YZ, and substitution of the latter factor into the square proves idempotence. Its entries are m(z,z′)/16. Its range lies in the subspace of vectors whose coordinates at antipodal pairs have opposite signs. The projection L onto this subspace consists of 2×2 blocks with diagonal 1/2 and off-diagonal −1/2. Thus L−P is positive semidefinite with diagonal 1/8. Between different antipodal pairs this gives

    |m(z,z′)| ≤ 2.                                                (2)

## Complex phases force too many common neighbours

For any contact xy across X,Y let D be the four common Z-neighbours. For z′ in D let v_{z′} be the phase of ⟨x,z′⟩⟨z′,y⟩ relative to ⟨x,y⟩. Expansion gives ∑ v_{z′} = √12. For every z in D, K₄-freeness gives ⟨x,F_z y⟩ = 2⟨x,y⟩. Inserting the diagonal expression for F_z yields

    m[D,D] v = 2√12 · 1.

This real matrix must be singular. Otherwise v would be real, and four real numbers of modulus one cannot sum to √12. There are no antipodal pairs in D. The diagonal is 6 and all off-diagonal moduli are at most two by (2). Therefore **every off-diagonal modulus in D is exactly two**. For a direct proof, take a nonzero null vector and an entry of greatest modulus. Equality is necessary in the triangle inequality for that row, so all four entries have that same modulus. Apply the argument to every row.

Fix z again. Call a ray z′ in a different antipodal pair marked if |m(z,z′)| = 2. Marks occur in antipodal pairs with opposite signs. There are at most three such pairs, since after z and its antipode the remaining squared sum is 24. Each marked pair shares 8+4 = 12 X-contacts with z, counted across its two members.

On the other hand each x adjacent to z sees at least three marked rays. Indeed take any y adjacent to both x and z. The four common Z-neighbours of xy include z and three marked rays. Counting over the twelve choices of x gives at least 36 incidences, the maximum permitted by three marked pairs. Thus there are exactly three such pairs and every x adjacent to z sees exactly three marked rays.

Choose a marked z′ with m(z,z′)=−2. In each other basis there are exactly four common neighbours of z,z′. Every such x in X sees four Y-neighbours in the neighbourhood of z. All four are adjacent to z′, since for each y the three marked Z-neighbours of xy must be the same three marked rays seen by x. Therefore the four common X-neighbours and four common Y-neighbours are completely joined. Likewise for the other two pairs of parts. This gives a triangle in the neighbourhood of z, a contradiction. ∎

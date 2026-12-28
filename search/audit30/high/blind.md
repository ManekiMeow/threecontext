## Initial derivation from the conditions alone

I fix a phase of each event with ⟨g_i,ψ⟩ = √p_i. I write J = ψψ*, T = 4F² − 12F + 9I − 9J. Since FJ = 3J, this is (2F − 3I − 3J)² and annihilates ψ. Positive data involving complex vectors can use the real part of their Hermitian Gram matrix, equivalently realification of the space. All averages below can have any nonnegative weights. Equality between differently indexed sums requires matching multiplicities.

### Curvature

Compressing F² to A leaves A + 3A(B+C)A + A(BC+CB)A, using letters for projections. Consequently ATA = A − 9J + 4A(BC+CB)A. The ith diagonal in the event basis equals δ_i = 1 − 9p_i since the surviving BC and CB terms require triangles. Thus tr AT = 10 − 9 = 1 and ATA ≤ A − J. The corresponding off-diagonal has contributions of both orders of length-three paths through the two other contexts. For endpoints in A and B the formula is ATB = −3AB − 9J + 4A(BA+CA+BC)B. These formulas may be tested in g or f coordinates, with each f_i contributing √p_i.

For global trace bounds let Q = Σ_{X≠Y} tr XY, D = Σ_{X≠Y} tr XYXY, C₄ = Σ_X tr XYXZ, H = Σ_X Re tr XYZ YZ with Y and Z the other two contexts in either order. The traces of powers of F for powers 1 through 5 are respectively

* 30
* 30 + Q
* 30 + 3Q
* 30 + 6Q + D + 4C₄
* 30 + 10Q + 5D + 20C₄ + 10H.

To see this compress repeated adjacent letters in the cyclic trace, rotate, and take real parts allowing reversal. Three different letters forming a reduced triangle give zero by support. For example the last line contains 20 words for each unordered pair reducing to a single edge, 10 for each alternating pair, 20 per central letter in XYXZ, 10 per singleton in XYZ YZ. Therefore tr FT² = −213 + 16Q − 16D − 64C₄ + 160H. Subtracting Σ_X ‖XTX‖²_F leaves Σ_X ‖(I−X)TX‖²_F ≥ 0. For grouped coefficient entries further lower bounds follow by projecting to a feature span or taking a mean before squaring with the correct weights.

### Adjacent mass and commutator

For a neighborhood N in X let q_N = Σ_{j∈N} f_j, m_N = ‖q_N‖² = ⟨q_N,ψ⟩. Then 9m_N is in [|N|−1,|N|], since |N|−9m_N = Σ_{j∈N} δ_j and the total defect in X equals 1. Both slacks, and their products with any nonnegative factors, are nonnegative.

For u = f_i in A set b = Bu, c = Cu, y = BCu, z = CBu. With R and S the projections onto N_B(i), N_C(i), we have RS = 0, Rb = b, Sc = c, Ry = 0, Sz = 0. Thus the commutator y−z has R component −Rz and S component Sy. Removing those components from the squared norm leaves ‖(I−R−S)(y−z)‖². On B beyond R one instead tests y−Bz+Rz, and on C beyond S one tests Cy−Sy−z. Entrywise Cauchy bounds or grouped Gram matrices follow.

### Root words, incidence and pair charges

For any reduced word w in A,B,C take v_w = w f_i by operator action from the right. Repeated letters compress, trailing A acts trivially, and ⟨ψ,v_w⟩ = p_i. Real moments are keyed by compression of w* w' between two A endpoints, allowing reversal. For words up to length three the Gram matrix of ψ and v_w is PSD. Other Gram matrices arise from applying square roots of positive operators to the list of vectors of any available length. In particular 41I−20F+19J ≥ 0 by the stated bound off ψ. Also X − J − XTX ≥ 0 by the trace identity above.

Neighborhood sums q_N, all their projections X q_N and iterated sums Σ_{j∈N} q_{N_Y(j)} are vectors. Reversing the edges of an incidence sum exchanges its endpoints and contributes exactly one copy per incident edge. For i fixed, q_{N_B(i)} and q_{N_C(i)} are orthogonal with inner product p_i against f_i. The corresponding Gram data and their projections can be accumulated without products of unknown averages.

For any pair, t_ij = ⟨g_i,Tg_j⟩ is a Gram entry for (2F−3I−3J)g_i. Hence |t_ij|² ≤ δ_iδ_j. In f coordinates this becomes |⟨f_i,Tf_j⟩|² ≤ p_i p_j δ_iδ_j. Combining with scalar features yields Gram inequalities with a nonnegative addition on the squared-entry diagonal.

### Local pencil

The Gram matrix in order b,c,y,z has diagonal β = ‖b‖², γ = ‖c‖², η = ‖y‖², ζ = ‖z‖². Its strictly upper triangle in row order is 0,0,ζ,η,0,Re⟨y,z⟩. The zeros use b ⟂ c and projection idempotence. Appending u gives inner products β,γ,0,0 and norm squared p_i. Appending ψ gives p_i against all five vectors and norm squared one. Perpendicular projection off ψ subtracts the all-ones matrix multiplied by p_i² from the five-vector block.

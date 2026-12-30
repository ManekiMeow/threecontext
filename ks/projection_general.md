# Global covariance across neighbourhood contexts

For four bases (`H` denotes the nonorthogonality graph), a flag means a pair xy of labels from distinct bases X,Y and a third basis Z. Include nonedges here. Put q_xy=9|⟨x,y⟩|² and H_xy=1_{xy∈H}. At the flag define

    h = ∑_{z∈Z} H_xz H_yz,        D = ∑_{z∈Z} q_xz q_yz,
    G = (1/2) ∑_{z∈Z} (H_xz q_yz + q_xz H_yz).

Use expectations over all 12d² flags. Then E hq = E H G, E H D = E qG by summing triangle contributions, and E G = 9 E H, E D = 81/d, E q = 9/d. The following matrix is positive semidefinite.

    [ 27 E H   + 6 E hq − E hD       27 E q + 6 E qG − E GD ]
    [ 27 E q   + 6 E qG − E GD       27 E q² + 6 E qD − E D² ].

**Proof.** Let B=λH+μq, F_z=∑_{x outside Z} B_xz P_x, and for each z′ in Z, R_X(z,z′)=∑_{x∈X} B_xz q_xz′/9. Then tr F_z²≥ ∑_{z′}(∑_X R_X)²≥3∑_{z′,X<Y} R_X R_Y. Sum over z. The left side becomes ∑flags [B_xy²+2 q_xy (λ²h+2λμG+μ²D)/9]. The right side becomes (1/27)∑flags D(λ²h+2λμG+μ²D), as claimed. The two slacks are off-diagonal Frobenius energy in basis Z, and differences between the three R_X.

For the flat case q=(9/k) H, with k contacts per row throughout, each h has mean k²/d. The upper-left scalar inequality, divided by (9/k)², gives

    ∑_{edge flags} (k−h)² + ∑_{nonedge flags} h² ≤ (4k/3)∑_{edge flags}(k−h).

Both sums of the unsquared quantities agree. Write h̄ for the mean over edge flags. Cauchy gives k−h̄ ≤ 4k(d−k)/(3d), or d ≥ 4k²/(k+3h̄). In the K₄-free case h̄ ≤ floor(k−√k)/2 by common-neighbour projection. Thus d ≥ 8k²/(2k+3 floor(k−√k)). Equality in Cauchy requires constant h separately on edges and nonedges and both covariance slacks zero. See [the equality argument](flat24.md) for how the cubic trace and phases exclude equality at k=12,d=24.

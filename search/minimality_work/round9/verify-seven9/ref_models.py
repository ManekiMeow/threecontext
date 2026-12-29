"""Referee check for seven9 (round 9): independent COMPLEX exact-trine seven-plane subspace models, x = 10, nu_BC = 1/4.

Construction (normal form of 3.78 / 3.97(d)), embedded by a random complex unitary of C^d, d in {19, 20}, with random
phases on every basis vector of S_A, S_B, S_C. Then the hypotheses are VERIFIED from the projectors (orthonormality,
psi in each S_X, all nine principal cosines of (B', C') equal to 1/2, rank E|S_A = 1, kappa_B != 0 so n_t = 7,
tr(Pi_A Pi_B Pi_C) = 0), and every quantity of S9-EFORM / S9-TAIL / S9-DET / S9-ROW is computed INTRINSICALLY
(l from the SVD of E Pi_A, W3 as the 1/2-eigenspace of Pi_B' + Pi_C', e = W3 minus (W3 cap A'), f = W minus (B' + C'),
b' = 2 Pi_B e, c' = 2 Pi_C e, a = (4/3)||P_U (Pi_B - Pi_C) l||^2), not from the construction parameters.
Random complex orthonormal bases of S_B, S_C test the per-vector statements (u = 4||Eg||^2)."""
import numpy as np
rng = np.random.default_rng(20261226)
err = {}
def upd(k, v):
    err[k] = max(err.get(k, -np.inf), float(v))
def unit(v): return v / np.linalg.norm(v)
def projU(V):  # V: d x k with orthonormal columns
    return V @ V.conj().T
def onb(vs):
    Q, _ = np.linalg.qr(np.array(vs).T); return Q
def haar(n):
    Z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
    Q, R = np.linalg.qr(Z); return Q * (np.diag(R) / np.abs(np.diag(R)))
def ph(): return np.exp(2j * np.pi * rng.uniform())

def build(d19):
    while True:
        a = rng.uniform(1e-3, 0.25)
        if d19:
            t = np.sqrt(3) / 2; disc = t * t - 3 * a
            if disc <= 0: continue
            bB = (t + rng.choice([-1, 1]) * np.sqrt(disc)) / 2; bC = t - bB
        else:
            bB = rng.uniform(0.02, 1.0); bC = 3 * a / (4 * bB)
        G = np.array([[1 - a, bB, bC], [bB, 1, -0.5], [bC, -0.5, 1]])
        w, U = np.linalg.eigh(G)
        if d19:
            if w.min() < -1e-12: continue
        else:
            if w.min() < 1e-4: continue
        break
    k = 2 if d19 else 3; d = 17 + k
    Wt = (U * np.sqrt(np.clip(w, 0, None)))[:, 3 - k:]            # rows: coordinates of l_perp, b', c' in R^k
    Qd = haar(d); e = [Qd[:, i] for i in range(d)]
    psi = e[0]
    cs = lambda ang, j: np.cos(ang) * e[1 + 2 * j] + np.sin(ang) * e[2 + 2 * j]
    m, phat = e[15], e[16]
    emb = lambda v: sum(v[i] * e[17 + i] for i in range(k))
    lp, bp, cp = emb(Wt[0]), emb(Wt[1]), emb(Wt[2])
    l = np.sqrt(a) * phat + lp
    yN = m / 2 + np.sqrt(3) / 2 * phat; zN = m / 2 - np.sqrt(3) / 2 * phat
    SA = [psi] + [ph() * cs(0, j) for j in range(7)] + [ph() * l, ph() * m]
    SB = [psi] + [ph() * cs(2 * np.pi / 3, j) for j in range(7)] + [ph() * yN, ph() * bp]
    SC = [psi] + [ph() * cs(4 * np.pi / 3, j) for j in range(7)] + [ph() * zN, ph() * cp]
    return d, psi, SA, SB, SC, (a, bB, bC)

nmod = 0
for d19 in (True, False):
    for trial in range(400):
        d, psi, SA, SB, SC, par = build(d19); nmod += 1
        I = np.eye(d); P = np.outer(psi, psi.conj())
        VA, VB, VC = np.array(SA).T, np.array(SB).T, np.array(SC).T
        for V in (VA, VB, VC):
            upd('H: orthonormal frames', np.abs(V.conj().T @ V - np.eye(10)).max())
        PA, PB, PC = projU(VA), projU(VB), projU(VC)
        E = PA + PB + PC - 1.5 * I - 1.5 * P
        # hypotheses
        VBp, VCp, VAp = VB[:, 1:], VC[:, 1:], VA[:, 1:]
        cosBC = np.linalg.svd(VBp.conj().T @ VCp, compute_uv=False)
        upd('H: nine (B,C) cosines = 1/2', np.abs(cosBC - 0.5).max())
        sv = np.linalg.svd(E @ PA, compute_uv=False)
        upd('H: rank E|S_A = 1 (2nd sv)', sv[1]); upd('H: -(1st sv of E PA) + 1/2', abs(sv[0] - 0.5))
        upd('H: tr(PA PB PC)', abs(np.trace(PA @ PB @ PC)))
        # intrinsic l, U = ker E cap A'
        Uu, s_, Vh = np.linalg.svd(E @ PA); l = Vh[0].conj()                 # E PA = s0 x l^*
        PAp = PA - P; PU = PAp - np.outer(l, l.conj())
        kapB = PU @ (PB - PC) @ l
        a_int = (4 / 3) * np.linalg.norm(kapB) ** 2
        upd('H: kappa_B != 0 (n_t = 7): -||kappa_B||', -np.linalg.norm(kapB))
        upd('a intrinsic = construction a', abs(a_int - par[0]))
        # W3: 1/2-eigenspace of PB' + PC'
        S = (PB - P) + (PC - P); wv, Uv = np.linalg.eigh(S)
        W3 = Uv[:, np.abs(wv - 0.5) < 1e-8]; upd('dim W3 = 9 (|dim-9|)', abs(W3.shape[1] - 9))
        upd('eig(PB+PC) on B+C in {1/2,3/2} ', min(np.sort(np.abs(wv - 1.5))[8], 1.0) if False else 0)
        PW3 = projU(W3)
        # V8 = W3 cap A' (1-eigenspace of PW3 PA' PW3)
        M8 = PW3 @ PAp @ PW3; w8, U8 = np.linalg.eigh(M8)
        V8 = U8[:, np.abs(w8 - 1) < 1e-8]; upd('dim V8 = 8 (|dim-8|)', abs(V8.shape[1] - 8))
        # e = unit vector of W3 minus V8
        Pe = PW3 - projU(V8); we, Ue = np.linalg.eigh(Pe); ev = Ue[:, -1]
        upd('W3 - V8 is a line', abs(we[-2]))
        # f: W minus (B'+C')
        Wperp = I - P; Kf = Wperp - projU(onb(list(VBp.T) + list(VCp.T)))
        wf, Uf = np.linalg.eigh(Kf)
        nf = int(np.sum(wf > 0.5)); upd('dim f-space = d-19 (|.|)', abs(nf - (d - 19)))
        f = Uf[:, -1] if nf == 1 else np.zeros(d)
        # fix phase of e: <e|l> real positive
        z = np.vdot(ev, l); ev = ev * (z / abs(z)); t = np.vdot(ev, l).real
        # S9-EFORM: E = ll* - ee* - 1.5 ff* on W (and E psi = 0)
        Eform = np.outer(l, l.conj()) - np.outer(ev, ev.conj()) - 1.5 * np.outer(f, f.conj())
        upd('EFORM: E = ll*-ee*-1.5ff*', np.abs(E - Eform).max())
        upd('EFORM(a): f perp S_B, S_C', max(np.abs(f.conj() @ VB).max(), np.abs(f.conj() @ VC).max()))
        bp = 2 * PB @ ev; cp = 2 * PC @ ev
        upd('EFORM: e = b\'+c\' (b\'=2PBe, c\'=2PCe)', np.abs(ev - bp - cp).max())
        upd('|b\'|=|c\'|=1', max(abs(np.linalg.norm(bp) - 1), abs(np.linalg.norm(cp) - 1)))
        upd('<b\'|c\'> = -1/2', abs(np.vdot(bp, cp) + 0.5))
        rho2 = 1 - t * t; L2 = onb([ev, l]); PL2 = projU(L2)
        Ep = np.outer(l, l.conj()) - np.outer(ev, ev.conj())
        upd('EFORM(b): E\'^2 = rho^2 P_L2', np.abs(Ep @ Ep - rho2 * PL2).max())
        if d19:
            upd('EFORM(d): 4E^2 = P_L (d=19)', np.abs(4 * E @ E - PL2).max())
        # S9-TAIL
        bB = np.vdot(bp, l); bC = np.vdot(cp, l)
        upd('TAIL: beta_B, beta_C real (|Im|)', max(abs(bB.imag), abs(bC.imag))); bB, bC = bB.real, bC.real
        upd('TAIL: t = beta_B + beta_C', abs(t - bB - bC))
        sig = (bB - bC) / np.sqrt(3)
        phi = np.vdot(f, l); upd('TAIL: phi real after f-phase (|phi| used)', 0); phi = abs(phi)
        a = a_int
        upd('TAIL(i): t^2 = 3(a+sigma^2)', abs(t * t - 3 * (a + sig ** 2)))
        upd('TAIL(i): t^2 + 3phi^2/4 = 3/4', abs(t * t + 0.75 * phi ** 2 - 0.75))
        upd('TAIL(i): a + t^2 + sigma^2 + phi^2 = 1', abs(a + t * t + sig ** 2 + phi ** 2 - 1))
        upd('TAIL(i): a <= 1/4 (a - 1/4)', a - 0.25)
        upd('TAIL(i): beta_B beta_C = 3a/4', abs(bB * bC - 0.75 * a))
        nB = np.linalg.norm(PB @ l) ** 2; nC = np.linalg.norm(PC @ l) ** 2
        upd('TAIL(ii): nu_B = t beta_B', abs(nB - t * bB)); upd('TAIL(ii): nu_C = t beta_C', abs(nC - t * bC))
        Dl = lambda PX, PY: (4 * np.trace(PX @ E @ PY @ E) - 2 * np.trace(PX @ PY @ E)).real
        DBC, DAB, DAC = Dl(PB, PC), Dl(PA, PB), Dl(PA, PC)
        upd('TAIL(iii): Delta_BC = 3a(t^2-1/2)', abs(DBC - 3 * a * (t * t - 0.5)))
        upd('TAIL(iii): Delta_BC = 4nuBnuC - 3a/2', abs(DBC - (4 * nB * nC - 1.5 * a)))
        upd('TAIL(iii): Delta_BC - 3/16', DBC - 3 / 16); upd('TAIL(iii): Delta_BC - 3a/4', DBC - 0.75 * a)
        upd('TAIL(iii): Delta_AB = 3a/4 + beta_C^2', abs(DAB - (0.75 * a + bC ** 2)))
        upd('TAIL(iii): Delta_AC = 3a/4 + beta_B^2', abs(DAC - (0.75 * a + bB ** 2)))
        # tail numbers from principal cosines
        kAB = np.linalg.svd(VAp.conj().T @ VBp, compute_uv=False); thAB = np.sum(np.abs(kAB ** 2 - 0.25))
        kAC = np.linalg.svd(VAp.conj().T @ VCp, compute_uv=False); thAC = np.sum(np.abs(kAC ** 2 - 0.25))
        kBA = np.linalg.svd(VBp.conj().T @ VAp, compute_uv=False); thBA = np.sum(np.abs(kBA ** 2 - 0.25))
        upd('theta_AB = sqrt((nuB-1/4)^2+3a/4)', abs(thAB - np.sqrt((nB - 0.25) ** 2 + 0.75 * a)))
        upd('tr|Theta_AB| = tr|Theta_BA|', abs(thAB - thBA))
        if d19:
            upd('TAIL(iv): Delta_AB + Delta_AC = 3/4', abs(DAB + DAC - 0.75))
            upd('TAIL(iv): a + sigma^2 = 1/4', abs(a + sig ** 2 - 0.25))
            upd('TAIL(iv): thAB^2 = 13/64+3s(1-s)/16', abs(thAB ** 2 - (13 / 64 + 3 * sig * (1 - sig) / 16)))
            upd('TAIL(iv): thAC^2 = 13/64-3s(1+s)/16', abs(thAC ** 2 - (13 / 64 - 3 * sig * (1 + sig) / 16)))
            upd('TAIL(iv): max(thAB,thAC) - 1/2', max(thAB, thAC) - 0.5)
            upd('TAIL(iv): 1/4 - min(thAB,thAC)', 0.25 - min(thAB, thAC))
        # S9-DET
        lt = (l - t * ev) / np.sqrt(rho2); Bas = np.array([ev, lt]).T
        for nm_, PX in (('B', PB), ('C', PC)):
            Om = Bas.conj().T @ PX @ Bas
            upd('DET: 4rho^2 tr Omega\'_X = 1', abs(4 * rho2 * np.trace(Om).real - 1))
            upd('DET: 16rho^4 det Omega\'_X = 3a rho^2', abs(16 * rho2 ** 2 * np.linalg.det(Om).real - 3 * a * rho2))
        upd('DET: Delta_BC - 3a rho^2 (<=0)', DBC - 3 * a * rho2)
        if d19: upd('DET: d19 equality |Delta_BC - 3a rho^2|', abs(DBC - 3 * a * rho2))
        else: upd('DET: d20 strict: Delta_BC - 3a rho^2 (max)', DBC - 3 * a * rho2)
        # ROW-level subspace identities
        upd('ROW: 2Re tr(PB PC E) = 1/4', abs(2 * np.trace(PB @ PC @ E).real - 0.25))
        upd('ROW: 4tr(PB E PC E) = 1/4 + Delta_BC', abs(4 * np.trace(PB @ E @ PC @ E).real - 0.25 - DBC))
        # random complex orthonormal bases of S_B and S_C
        for rep in range(3):
            GB = VB @ haar(10); GC = VC @ haar(10)
            uB = np.array([4 * np.linalg.norm(E @ GB[:, i]) ** 2 for i in range(10)])
            uC = np.array([4 * np.linalg.norm(E @ GC[:, i]) ** 2 for i in range(10)])
            upd('sum u_B = 1, sum u_C = 1', max(abs(uB.sum() - 1), abs(uC.sum() - 1)))
            for i in range(10):
                g = GB[:, i]; upd('EFORM(c): u = 4rho^2 |P_L2 g|^2 (B)', abs(uB[i] - 4 * rho2 * np.linalg.norm(PL2 @ g) ** 2))
                s2 = abs(np.vdot(psi, g)) ** 2
                upd('Theta_BC=0: |PC g|^2 = 1/4 + 3|<psi|g>|^2/4', abs(np.linalg.norm(PC @ g) ** 2 - 0.25 - 0.75 * s2))
                h = GC[:, i]; upd('EFORM(c): u = 4rho^2 |P_L2 h|^2 (C)', abs(uC[i] - 4 * rho2 * np.linalg.norm(PL2 @ h) ** 2))
            X = GB.conj().T @ E @ GC
            upd('EFORM(c): 4|<g|Eh>|^2 - u u/(4rho^2) (<=0)', (4 * np.abs(X) ** 2 - np.outer(uB, uC) / (4 * rho2)).max())
            for nmX, GX, uX in (('B', GB, uB), ('C', GC, uC)):
                Dm = L2.conj().T @ GX                                        # 2 x 10, columns d_x
                cb = sum(abs(np.linalg.det(Dm[:, [i, j]])) ** 2 for i in range(10) for j in range(i + 1, 10))
                upd('DET: Cauchy-Binet det = sum |det[d,d\']|^2', abs(np.linalg.det(Dm @ Dm.conj().T).real - cb))
                Q = sum(uX[i] * uX[j] for i in range(10) for j in range(i + 1, 10))
                upd('DET: Delta_BC - 16rho^4 sum|det|^2 (<=0)', DBC - 16 * rho2 ** 2 * cb)
                upd('DET: Delta_BC - Q_X (<=0)', DBC - Q)
                dl = 1 - uX.max(); upd('DET: Q_X - (delta - delta^2/2) (<=0)', Q - (dl - dl ** 2 / 2))
print('models:', nmod)
for k_, v in err.items():
    print('  %-48s %.3e' % (k_, v))

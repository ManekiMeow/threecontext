"""NCHV inequality test of H33 on the Red Pitaya loopback (OUT1 -> IN1, OUT2 -> IN2), with ideal modulators and
detectors: the cables stand in for IM1 + homodyne (IN1 sees the field of the prepared pulses, linearly) and for
IM2 + photodetector (IN2 sees the field of the output pulses; the detector is ideal, so the click probability of
outcome j is the energy of output bin j's mode, b_j^2, normalized over all 20 outcomes of the context).

The inequality is Eq. (2) of the Perkel paper (arXiv:2208.07794, Perkel/), for the exclusivity graph G of H33
(33 events, |E(G)| = 432 orthogonal pairs):

    S - D <= alpha(G) = 2 (NCHV),  S = sum_i P(1|i) = 3 (quantum),  D = sum_{(i,j) in E(G)} P(1,1|i,j),

with P(1,1|i,j) = P(1|i) P(1|j, i=1) (Methods, Eq. (13)): prepare ray i and measure the context of j. D punishes
every deviation from ideal orthogonality. Each unordered pair is counted once, as the mean of its two orders, as in
the Perkel analysis; the larger of the two orders is reported as well.

Runs on the board as root, after `fpgautil -b h33.bit.bin`:

    cd /root/h33 && python3 h33_nchv.py [--out nchv.npz] [--gain 0.5] [--xtalk [--xtalk-from earlier.npz]]

--xtalk measures the bin crosstalk of the electronics (OUT1 -> IN1 into a, and OUT2 -> IN2 into the output bins)
and folds its inverse into the matrices (fpga-design.md section 2): U is loaded as Y^-1 U X^-1. The results are in
fpga/README.md ("NCHV test") and fpga/nchv.log.
"""
import argparse, time
import numpy as np
import h33_pitaya as drv
from h33_pitaya import H33Pitaya, NBINS, FRAME, FS_AMP

CTX = ("A", "B", "C")


def events(z):
    """(context, row) of the 33 events and their vectors."""
    ev = [(k, j) for k in range(3) for j in range(int(z["n_events"][k]))]
    return ev, np.array([z["bases"][k][j] for k, j in ev])


def orth_pairs(vecs, tol=1e-9):
    G = vecs @ vecs.T
    n = len(vecs)
    return [(u, v) for u in range(n) for v in range(u + 1, n) if abs(G[u, v]) < tol]


class Bench:
    def __init__(self, rp, path, gain=0.5, frames=64, reps=4, tpl2=(1, 1, 1, 1, 0)):
        self.rp, self.path, self.gain, self.frames, self.reps = rp, path, gain, frames, reps
        self.tpl2 = np.asarray(tpl2, float)
        self.start2 = None
        self.U = None

    # ------------------------------------------------------------------ setup
    def configure(self):
        rp = self.rp
        rp.stop()
        rp.load_realization(self.path)
        self.U = [np.array(U) for U in rp.realization["bases"]]
        rp.out_gain = self.gain
        rp.set_timing()
        rp.set_dc_balance(1, n_comp=4, preemphasis_tau=None)   # ideal (DC-coupled) modulators: no pre-emphasis
        rp.set_dc_balance(2, n_comp=4, preemphasis_tau=None)
        rp.out_gain = self.gain                                  # set_dc_balance resets it
        rp._write_tpl_out()
        rp._ctrl(lut1=False, lut2=False, tri1=False, tri2=False, adc_neg=False, dac1_neg=False, dac2_neg=False)
        rp.mode("run")
        rp.interferometer("B")
        rp.prepare("psi")
        rp.start()
        time.sleep(0.01)
        self.offset = rp.measure_in_offset()[0]
        self.in_delay = rp.measure_in_delay()
        rp.prepare("psi")
        time.sleep(1e-3)
        rp.calibrate_input()

    def set_in_delay(self, d):
        rp = self.rp
        rp.set_timing(in_delay=d, out1_off=rp.timing["out1_off"])
        rp.prepare("psi")
        time.sleep(1e-3)
        rp.calibrate_input()
        self.in_delay = d

    def load_matrices(self, Ms):
        """Matrices actually loaded (ideal: the bases; with --xtalk: corrected ones)."""
        rp = self.rp
        for slot, M in enumerate(Ms):
            rp.load_matrix(slot, M)
        rp._write_shifts()

    # ------------------------------------------------------------------ readout
    def _raw2(self):
        return np.mean([self.rp.capture_raw(16, ch=2).astype(float).mean(0) for _ in range(self.reps)], 0)

    def baseline2(self):
        """IN2 with the outputs running on a dark preparation (the IN level depends on DAC activity)."""
        rp = self.rp
        keep = rp.prep_amps
        for i in range(NBINS):
            rp.io.write32(drv.PREP + (i << 2), 0)
        time.sleep(2e-3)
        self.base2 = self._raw2()
        for i, v in enumerate(keep):
            rp.io.write32(drv.PREP + (i << 2), drv.s(int(v), 16))
        time.sleep(2e-3)

    def bins2(self, raw2, start=None, tpl=None):
        start = self.start2 if start is None else start
        tpl = self.tpl2 if tpl is None else np.asarray(tpl, float)
        r = raw2 - self.base2
        idx = (start + np.arange(5 * NBINS)) % FRAME
        return (r[idx].reshape(NBINS, 5) * tpl[None, :]).sum(1)

    def align2(self, y, raw2):
        """Frame sample of IN2 at which output bin 0 starts: the best linear fit of the IN2 bins to y."""
        best = None
        for s in range(FRAME):
            b = self.bins2(raw2, s)
            g = (b @ y) / (y @ y)
            res = np.linalg.norm(b - g * y) / np.linalg.norm(b)
            if g > 0 and (best is None or res < best[1]):
                best = (s, res)
        self.start2 = best[0]
        return best

    def measure(self, prep, ctx):
        """(y frame-averaged, IN2 bin amplitudes) for a preparation measured in a context."""
        rp = self.rp
        rp.interferometer(ctx)
        rp.prepare(prep)
        time.sleep(2e-3)
        a, y = rp.capture(self.frames)
        raw2 = self._raw2()
        return a.astype(float).mean(0), y.astype(float).mean(0), raw2


def probs(b):
    b = np.asarray(b, float)
    return b ** 2 / (b ** 2).sum()


def nchv(P_psi, cond, ev, pairs):
    """S, D (mean of the two orders), D (max of the two orders), and D split by pair class."""
    n = len(ev)
    S = float(sum(P_psi[ev[u][0]][ev[u][1]] for u in range(n)))
    Pu = np.array([P_psi[k][j] for k, j in ev])
    D, Dmax, split = 0.0, 0.0, {}
    for u, v in pairs:
        t_uv = Pu[u] * cond[u][ev[v][0]][ev[v][1]]
        t_vu = Pu[v] * cond[v][ev[u][0]][ev[u][1]]
        D += 0.5 * (t_uv + t_vu)
        Dmax += max(t_uv, t_vu)
        key = "".join(sorted((CTX[ev[u][0]], CTX[ev[v][0]])))
        split[key] = split.get(key, 0.0) + 0.5 * (t_uv + t_vu)
    return S, D, Dmax, split


def run(bench, ev, pairs, label):
    """The whole NCHV measurement with the matrices currently loaded; returns a dict of results."""
    rp = bench.rp
    rp.interferometer("B"); rp.prepare("psi"); time.sleep(2e-3)
    bench.baseline2()
    a, y, raw2 = bench.measure("psi", "B")
    s, res = bench.align2(y, raw2)
    out = dict(start2=s, align_res=res)
    readouts = ("y", "in2")
    P_psi = {r: [] for r in readouts}
    for k, c in enumerate(CTX):
        a, y, raw2 = bench.measure("psi", c)
        P_psi["y"].append(probs(y))
        P_psi["in2"].append(probs(bench.bins2(raw2)))
    cond = {r: [] for r in readouts}
    for k_i, j_i in ev:
        row = {r: [] for r in readouts}
        for k, c in enumerate(CTX):
            a, y, raw2 = bench.measure((CTX[k_i], j_i), c)
            row["y"].append(probs(y))
            row["in2"].append(probs(bench.bins2(raw2)))
        for r in readouts:
            cond[r].append(row[r])
    rp.interferometer("B"); rp.prepare("psi")
    for r in readouts:
        S, D, Dmax, split = nchv(P_psi[r], cond[r], ev, pairs)
        Sk = [float(sum(P_psi[r][k][:len([e for e in ev if e[0] == k])])) for k in range(3)]
        leak = [cond[r][u][ev[v][0]][ev[v][1]] for u, v in pairs] + [cond[r][v][ev[u][0]][ev[u][1]] for u, v in pairs]
        out[r] = dict(S=S, D=D, Dmax=Dmax, split=split, Sk=Sk, P_psi=np.array(P_psi[r]), cond=np.array(cond[r]),
                      leak_mean=float(np.mean(leak)), leak_max=float(np.max(leak)))
        print(f"  {label}, readout {r:3s}: S = {S:.4f} (A {Sk[0]:.4f}, B {Sk[1]:.4f}, C {Sk[2]:.4f}), "
              f"D = {D:.4f} (max order {Dmax:.4f}; " + ", ".join(f"{k} {v:.4f}" for k, v in sorted(split.items()))
              + f"), mean P(1|j,i=1) {100 * np.mean(leak):.3f} %, max {100 * np.max(leak):.2f} %"
              + f"  ->  S - D = {S - D:.4f}", flush=True)
    return out


# ---------------------------------------------------------------------------------- crosstalk calibration
def xtalk_in(bench, amp=0.5):
    """X with a = X amps (normalized so that diag(X) ~ 1): one bin at a time, +amp and -amp, half the difference
    (cancels the baseline). Measured in bypass mode."""
    rp = bench.rp
    X = np.zeros((NBINS, NBINS))
    for i in range(NBINS):
        cols = []
        for sgn in (1, -1):
            v = np.zeros(NBINS); v[i] = sgn
            rp.prepare(v)
            time.sleep(2e-3)
            a, _ = rp.capture(bench.frames)
            cols.append(a.astype(float).mean(0) / (rp.alpha * 2.0 ** -rp.a_shift) / FS_AMP)
        X[:, i] = 0.5 * (cols[0] - cols[1])
    return X


def xtalk_out(bench):
    """Y with b = Y y (IN2 bin amplitudes per y): in bypass mode y = a, so prepare single bins on OUT1 and regress
    the IN2 bins on the y actually played (both signs)."""
    rp = bench.rp
    Ys, Bs = [], []
    rp.mode("bypass")
    for i in range(NBINS):
        for sgn in (1, -1):
            v = np.zeros(NBINS); v[i] = sgn
            rp.prepare(v)
            time.sleep(2e-3)
            a, y = rp.capture(bench.frames)
            Ys.append(y.astype(float).mean(0))
            Bs.append(bench.bins2(bench._raw2()))
    rp.mode("run")
    Ys, Bs = np.array(Ys), np.array(Bs)
    Yt, *_ = np.linalg.lstsq(Ys, Bs, rcond=None)      # Bs = Ys Y^T
    return Yt.T


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--realization", default="H33_alt_balanced.npz")
    ap.add_argument("--out", default="nchv.npz")
    ap.add_argument("--gain", type=float, default=0.5, help="output scale (full scale clips the LV ADC)")
    ap.add_argument("--xtalk", action="store_true", help="also run with the measured crosstalk folded into U")
    ap.add_argument("--xtalk-from", default=None,
                    help="with --xtalk: reuse the crosstalk matrices X, Y of an earlier run's .npz instead of measuring")
    args = ap.parse_args(argv)

    rp = H33Pitaya()
    z = np.load(args.realization)
    ev, vecs = events(z)
    pairs = orth_pairs(vecs)
    print(f"H33: {len(ev)} events, {len(pairs)} orthogonal pairs (edges of the exclusivity graph); "
          f"NCHV bound 2, quantum 3")
    bench = Bench(rp, args.realization, gain=args.gain)
    bench.configure()
    print(f"IN1 offset {bench.offset:.1f} codes, in_delay {bench.in_delay}, out_gain {args.gain}, "
          f"a_shift {rp.a_shift}, alpha {rp.alpha:.4f}", flush=True)
    results = {}
    results["plain"] = run(bench, ev, pairs, "as built")
    if args.xtalk:
        if args.xtalk_from:
            old = np.load(args.xtalk_from)
            X, Y = old["X"], old["Y"]
            print(f"crosstalk matrices from {args.xtalk_from}")
        else:
            X = xtalk_in(bench)
            bench.baseline2()
            Y = xtalk_out(bench)
        Xn = X / np.mean(np.diag(X))
        Yn = Y / np.mean(np.diag(Y))
        print(f"crosstalk OUT1 -> a: largest off-diagonal {np.abs(Xn - np.diag(np.diag(Xn))).max():.4f}, "
              f"diagonal spread {np.ptp(np.diag(Xn)):.4f}; y -> IN2 bins: largest off-diagonal "
              f"{np.abs(Yn - np.diag(np.diag(Yn))).max():.4f}, diagonal spread {np.ptp(np.diag(Yn)):.4f}", flush=True)
        Ms = [np.linalg.solve(Yn, U) @ np.linalg.inv(Xn) for U in bench.U]
        bench.load_matrices(Ms)
        rp.interferometer("B"); rp.prepare("psi"); time.sleep(2e-3); rp.calibrate_input()
        results["xtalk"] = run(bench, ev, pairs, "crosstalk-corrected")
        results["X"], results["Y"] = X, Y
        bench.load_matrices(bench.U)
    rp.stop()
    flat = {}
    for key, r in results.items():
        if isinstance(r, dict):
            for k2, v in r.items():
                if isinstance(v, dict):
                    for k3, w in v.items():
                        if not isinstance(w, dict):
                            flat[f"{key}_{k2}_{k3}"] = np.asarray(w)
                else:
                    flat[f"{key}_{k2}"] = np.asarray(v)
        else:
            flat[key] = np.asarray(r)
    np.savez(args.out, **flat)
    print(f"raw results in {args.out}; the system is left held")


if __name__ == "__main__":
    main()

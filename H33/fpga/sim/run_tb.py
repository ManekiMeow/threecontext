"""Simulate h33_core with OUT1 looped back into IN1 and check it bit-exactly against a numpy model.

Each scenario configures the core through the real driver (sw/h33_pitaya.py, with a recording backend), runs the
Icarus Verilog testbench sim/tb_core.v, and checks:
  * OUT1 and OUT2 windows sample by sample against the model (templates, arcsin LUT, compensation, pre-emphasis);
  * the ring buffer: a against the model integrator, y against the model 18-bit MAC;
  * zero mean per window (compensation), probabilities y^2 / sum y^2 against |<b|psi>|^2;
  * sync position and width, hold behaviour, late counters.
Usage: python3 H33/fpga/sim/run_tb.py            (needs iverilog; exits non-zero on any failure)
"""
import math, os, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FPGA = os.path.dirname(HERE)
H33 = os.path.dirname(FPGA)
sys.path.insert(0, os.path.join(FPGA, "sw"))
sys.path.insert(0, H33)
import h33_pitaya as drv
import h33

LOOP = 3
RTL = [os.path.join(FPGA, "rtl", f) for f in ("h33_core.v", "h33_in.v", "h33_mac.v", "h33_outch.v", "h33_sdpram.v")]
FAILS = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        FAILS.append(msg)


# ---------------------------------------------------------------------------------------------- bit-exact model
def sat(v, bits):
    lo, hi = -(1 << (bits - 1)), (1 << (bits - 1)) - 1
    return np.clip(v, lo, hi)


def compose(amps, tpl, lut=None, n_comp=4):
    """Data samples (100) and compensation level of one window, as h33_outch computes them."""
    amps = np.asarray(amps, dtype=np.int64); tpl = np.asarray(tpl, dtype=np.int64)
    x = sat((amps[:, None] * tpl[None, :]) >> 15, 16).ravel()
    if lut is None:
        v = x >> 2
    else:
        idx = np.minimum(np.abs(x) >> 2, 8191)
        v = np.where(x < 0, -lut[idx], lut[idx])
    recip = {1: 209715, 2: 104858, 3: 69905, 4: 52429, 5: 41943}.get(n_comp, 0)
    comp = int(sat(-((int(v.sum()) * recip) >> 20), 14))
    return v.astype(np.int64), comp


def window(v, comp, n_comp=4, comp_en=True):
    w = np.zeros(125, dtype=np.int64)
    if comp_en:
        w[:5 * n_comp] = comp
    w[25:] = v
    return w


def preemph(stream, k, leak, enable):
    """u_n = v_n + (acc_{n-1} * k) >> 24 with acc_n = acc_{n-1} + v_n - (acc_{n-1} >> leak)."""
    out, acc = np.zeros(len(stream), dtype=np.int64), 0
    for n, v in enumerate(stream):
        out[n] = sat(v + ((acc * k) >> 24), 14) if enable else v
        acc = acc + int(v) - (acc >> leak) if enable else 0
    return out


def integrate(x100, tpl_in, a_shift):
    x = np.asarray(x100, dtype=np.int64).reshape(20, 5)
    return sat((x * np.asarray(tpl_in, dtype=np.int64)[None, :]).sum(1) >> a_shift, 18)


def mac(C, a, y_shift):
    return sat((np.asarray(C, dtype=np.int64) @ np.asarray(a, dtype=np.int64)) >> y_shift, 16)


# ---------------------------------------------------------------------------------------------- running
def build():
    out = os.path.join(tempfile.gettempdir(), "h33_tb.vvp")
    subprocess.run(["iverilog", "-g2012", f"-Ptb_core.LOOP={LOOP}", "-o", out, "-s", "tb_core",
                    os.path.join(HERE, "tb_core.v")] + RTL, check=True)
    return out


def simulate(vvp, cmds, optics=False):
    d = tempfile.mkdtemp(prefix="h33_tb_")
    with open(os.path.join(d, "cmds.txt"), "w") as f:
        f.write("\n".join(cmds) + "\n")
    subprocess.run(["vvp", "-n", vvp] + (["+optics"] if optics else []), cwd=d, check=True,
                   stdout=subprocess.DEVNULL)
    tr = np.loadtxt(os.path.join(d, "trace.txt"), dtype=np.int64)
    reads = {}
    with open(os.path.join(d, "reads.txt")) as f:
        for line in f:
            a, v = line.split()
            reads.setdefault(int(a, 16), []).append(int(v, 16))
    return tr, reads


def writes(rec):
    return [f"W {a:05x} {v:08x}" for a, v in rec.log]


def frame_starts(tr, sync_off):
    """Cycles (trace time) at which fcnt == 0, from the rising edges of sync (visible one cycle after fcnt=sync_off)."""
    s = tr[:, 3]
    rise = np.where((s[1:] == 1) & (s[:-1] == 0))[0] + 1
    return tr[rise, 0] - 1 - sync_off


def series(tr, col, t0, n):
    t = tr[:, 0]
    i = np.searchsorted(t, t0)
    if i + n > len(t) or t[i] != t0 or t[i + n - 1] != t0 + n - 1:
        return None
    return tr[i:i + n, col]


def setup(lut=False, pre=False, ctx="B", prep="psi", n_comp=4):
    rec = drv.Recorder()
    rp = drv.H33Pitaya(rec)
    rp.load_realization(os.path.join(H33, "H33_alt_balanced.npz"))
    rp.set_timing(in_delay=25 + drv.PIPE + LOOP, out1_off=0)
    rp.set_dc_balance(1, n_comp=n_comp, preemphasis_tau=3.18e-6 if pre else None)
    rp.set_dc_balance(2, n_comp=n_comp, preemphasis_tau=3.18e-6 if pre else None)
    luts = {}
    if lut:
        luts[1] = rp.set_lut(1, vpi=3.0, v_fs=0.5)
        luts[2] = rp.set_lut(2, vpi=3.0, v_fs=0.5)
    rp.interferometer(ctx)
    amps = rp.prepare(prep)
    return rp, rec, amps, luts


def analyse(rp, tr, reads, amps, luts, pre, ctx, prep_vec, label="", optics=False, p_tol=2e-3):
    """Bit-exact checks of OUT1, a, y and OUT2 over the whole run, from the release of the soft hold."""
    tpl_out = [drv.signed(rp.io.mem[drv.R["TPL_OUT"] + 4 * k], 16) for k in range(5)]
    tpl_in = [drv.signed(rp.io.mem[drv.R["TPL_IN"] + 4 * k], 16) for k in range(5)]
    n_comp = rp.io.mem[drv.R["NCOMP"]] & 7
    k1 = rp.io.mem.get(drv.R["PRE_K1"], 42196); k2 = rp.io.mem.get(drv.R["PRE_K2"], 42196)
    leak = rp.io.mem.get(drv.R["PRE_LEAK"], 16)
    t = rp.timing
    f0 = frame_starts(tr, 25)
    nwin = len(f0) - 1
    check(nwin >= 8, f"{label}: {len(f0)} frames seen in the trace")
    check(np.all(np.diff(f0) == 125), f"{label}: sync period is 125 samples")
    # OUT1: the first window after release is dark (its compose engine starts with it), then the prep every frame
    v1, c1 = compose(amps, tpl_out, luts.get(1), n_comp)
    w1 = window(v1, c1, n_comp)
    model1 = preemph(np.concatenate([np.zeros(125, np.int64)] + [w1] * (nwin - 1)), k1, leak, pre)
    got1 = series(tr, 1, f0[0] + t["out1_off"] + 6, 125 * nwin)
    check(got1 is not None and np.array_equal(got1, model1), f"{label}: OUT1 matches the model sample by sample "
          f"({nwin} frames)" + ("" if got1 is None else f", max |diff| {np.abs(got1 - model1).max()}"))
    check(abs(int(w1.sum())) <= 5 * n_comp, f"{label}: OUT1 window sum {int(w1.sum())} (data {int(v1.sum())}, "
          f"comp {c1} x {5 * n_comp}): zero mean within rounding")
    # captures: capture m integrates OUT1 window m (looped back); ring slot m % 64
    ncap = min(reads[drv.R["RING_CNT"]][-1], nwin)
    A = np.array([[drv.signed(reads[drv.RING_A + ((m % 64) << 7) + (i << 2)][-1], 18) for i in range(20)]
                  for m in range(ncap)])
    Y = np.array([[drv.signed(reads[drv.RING_Y + ((m % 64) << 7) + (i << 2)][-1], 16) for i in range(20)]
                  for m in range(ncap)])
    A_model = np.array([integrate(model1[125 * m + 25:125 * m + 125], tpl_in, rp.a_shift) for m in range(ncap)])
    if not optics:      # with the optics model in the loop, IN1 is no longer a copy of OUT1
        check(np.array_equal(A, A_model), f"{label}: ring a matches the integrator model for all {ncap} captures "
              f"(|a|_2 = {np.linalg.norm(A[-1]):.0f}, target {rp.a_target})")
    C = np.round(rp.realization["bases"][rp.contexts[ctx]] * 2.0 ** rp.slot_shift[rp.contexts[ctx]]).astype(int)
    check(all(np.array_equal(Y[m], mac(C, A[m], rp.y_shift)) for m in range(ncap)),
          f"{label}: ring y matches the 18-bit MAC model for all captures (y_shift {rp.y_shift})")
    # probabilities from the last capture
    U = rp.realization["bases"][rp.contexts[ctx]]
    p_th = (U @ prep_vec) ** 2 / (prep_vec @ prep_vec)
    p_y = Y[-1].astype(float) ** 2 / (Y[-1].astype(float) ** 2).sum()
    err = np.abs(p_y - p_th).max()
    if p_tol is None:
        print(f"  info  {label}: y^2 / sum y^2 vs |<b|v>|^2: max |diff| {err:.1e} (reported, not checked)")
    else:
        check(err < p_tol, f"{label}: y^2 / sum y^2 vs |<b|v>|^2: max |diff| {err:.1e} (tolerance {p_tol:.0e})")
    # OUT2: window n plays capture n - d (d found from the data), dark before
    got2 = series(tr, 2, f0[0] + t["out2_off"] + 6, 125 * nwin)
    best = None
    for d in range(1, 4):
        wins = [window(*compose(Y[n - d], tpl_out, luts.get(2), n_comp), n_comp) if 0 <= n - d < ncap
                else np.zeros(125, np.int64) for n in range(nwin)]
        model2 = preemph(np.concatenate(wins), k2, leak, pre)
        if got2 is not None and np.array_equal(got2, model2):
            best = d
            break
    check(best is not None, f"{label}: OUT2 matches the model sample by sample (window n plays capture n - {best})")
    v2, c2 = compose(Y[-1], tpl_out, luts.get(2), n_comp)
    w2 = window(v2, c2, n_comp)
    check(abs(int(w2.sum())) <= 5 * n_comp, f"{label}: OUT2 window sum {int(w2.sum())} (data {int(v2.sum())}, "
          f"comp {c2})")
    return Y[-1]


def reads_vec(reads, base, rp):
    """The 20 values of the last complete ring frame (the testbench read them after RING_CNT)."""
    n = reads[drv.R["RING_CNT"]][-1]
    slot = (n - 1) % 64
    return [reads[base + (slot << 7) + (i << 2)][-1] for i in range(20)]


def ring_reads(slots=None):
    cmds = ["R %05x" % drv.R["RING_CNT"]]
    return cmds


def scenario(vvp, label, frames=14, optics=False, p_tol=2e-3, **kw):
    print(f"\n[{label}]")
    rp, rec, amps, luts = setup(**kw)
    rp.start()
    cmds = writes(rec) + [f"C {125 * frames}"]
    # read RING_CNT, then every ring slot (the analysis picks the last complete one)
    cmds += ["W %05x 00000002" % drv.R["CAP"], "R %05x" % drv.R["RING_CNT"]]
    for slot in range(64):
        for i in range(20):
            cmds += ["R %05x" % (drv.RING_A + (slot << 7) + (i << 2)), "R %05x" % (drv.RING_Y + (slot << 7) + (i << 2))]
    cmds += ["R %05x" % drv.R[n] for n in ("LATE1", "LATE2", "CLIP1", "CLIP2", "FRAME_CNT", "STATUS")]
    tr, reads = simulate(vvp, cmds, optics)
    prep = kw.get("prep", "psi")
    if prep == "psi":
        vec = rp.realization["state"]
    elif isinstance(prep, tuple):
        vec = rp.realization["bases"][rp.contexts[prep[0]]][prep[1]]
    else:
        vec = np.asarray(prep, float)
    y = analyse(rp, tr, reads, amps, luts, kw.get("pre", False), kw.get("ctx", "B"), vec, label=label,
                optics=optics, p_tol=p_tol)
    last = {n: reads[drv.R[n]][-1] for n in ("LATE1", "LATE2", "CLIP1", "CLIP2")}
    check(last["CLIP1"] == 0 and last["CLIP2"] == 0, f"{label}: no clipping (clip counters {last['CLIP1']}, "
          f"{last['CLIP2']})")
    check(last["LATE1"] <= 1 and last["LATE2"] <= 2, f"{label}: late windows only at start-up "
          f"(OUT1 {last['LATE1']}, OUT2 {last['LATE2']})")
    return rp, tr, reads, y


def hold_test(vvp):
    print("\n[hold on DIO0_P]")
    rp, rec, amps, luts = setup()
    rp.start()
    cmds = writes(rec) + ["C 1300", "H 1", "C 300", "H 0", "C 1000"]
    cmds += ["R %05x" % drv.R[n] for n in ("HOLD_CNT", "STATUS", "LATE2")]
    tr, reads = simulate(vvp, cmds)
    t = tr[:, 0]
    held = tr[:, 4] == 1
    i_on = np.argmax(held)
    i_off = i_on + np.argmax(~held[i_on:])
    lat = 3
    inside = slice(i_on + lat, i_off)
    check(np.all(tr[inside, 1] == 0) and np.all(tr[inside, 2] == 0) and np.all(tr[inside, 3] == 0),
          f"hold: OUT1, OUT2 and sync are 0 from {lat} cycles after the hold flag until release "
          f"({i_off - i_on} cycles held)")
    f0 = frame_starts(tr[i_off:], 25)
    check(len(f0) > 0 and f0[0] == t[i_off], f"hold: the first frame after release starts at release "
          f"(frame start {f0[0] if len(f0) else None}, release {t[i_off]})")
    after = tr[i_off:i_off + 125 + 6]
    out2_first = series(tr, 2, t[i_off], 125 + rp.timing["out2_off"] + 6)
    check(out2_first is not None and np.all(out2_first == 0), "hold: OUT2 is dark until its first full frame "
          "after release")
    check(np.any(tr[i_off:, 2] != 0), "hold: OUT2 resumes after release")
    check(reads[drv.R["HOLD_CNT"]][-1] == 1, f"hold: HOLD_CNT = {reads[drv.R['HOLD_CNT']][-1]}")


def triangle_test(vvp):
    print("\n[triangle scan on OUT1]")
    rp, rec, amps, luts = setup()
    rp.set_dc_balance(1, n_comp=4, enable=False)
    rp.triangle(out1=True, out2=False, period_frames=8, amplitude=0.5)
    rp.start()
    tr, reads = simulate(vvp, writes(rec) + ["C 1500"])
    f0 = frame_starts(tr, 25)
    levels = []
    for fs in f0[1:-1]:
        w = series(tr, 1, fs + 6, 125)
        if w is None:
            continue
        data = w[25:].reshape(20, 5)[:, 0]
        # odd bins carry -L; the arithmetic shift x >> 2 rounds negative values down, hence the 1-LSB tolerance
        check(np.all(data[0::2] == data[0]) and np.all(np.abs(data[1::2] + data[0]) <= 1),
              f"triangle: alternating signs in frame at {fs} (bins {data[0]}, {data[1]})")
        levels.append(int(data[0]))
    steps = np.diff(levels)
    check(len(set(np.abs(steps)) - {0}) >= 1 and np.abs(steps).max() <= (round(4 * 16384 / 8) >> 2) + 1,
          f"triangle: one level per frame, levels {levels}")


def raw_capture_test(vvp):
    print("\n[raw capture: measure the OUT1 -> IN1 delay]")
    rp, rec, amps, luts = setup(prep=list(np.eye(20)[0]))
    rp.start()
    cmds = writes(rec) + ["C 400", "W %05x 00000301" % drv.R["CAP"], "C 800", "R %05x" % drv.R["CAP"]]
    cmds += ["R %05x" % (drv.RAW + (f << 9) + (k << 2)) for f in range(4) for k in range(125)]
    tr, reads = simulate(vvp, cmds)
    check(reads[drv.R["CAP"]][-1] & 0b100, "raw capture: done flag set")
    raw = np.array([[drv.signed(reads[drv.RAW + (f << 9) + (k << 2)][-1], 14) for k in range(125)]
                    for f in range(4)])
    d = drv.H33Pitaya.onset(raw)
    want = 25 + drv.PIPE + LOOP
    check(d == want, f"raw capture: pulse onset at frame sample {d} (expected 25 + {drv.PIPE} + {LOOP} = {want})")


def main():
    vvp = build()
    scenario(vvp, "psi, context B, LUT off, pre-emphasis off", ctx="B")
    scenario(vvp, "psi, context C, arcsin LUT + pre-emphasis (digital loop)", ctx="C", lut=True, pre=True,
             p_tol=None)
    scenario(vvp, "psi, context C, optics model, no corrections", ctx="C", optics=True, frames=40, p_tol=None)
    scenario(vvp, "psi, context C, optics model, arcsin LUT + pre-emphasis", ctx="C", lut=True, pre=True,
             optics=True, frames=40, p_tol=2e-3)
    scenario(vvp, "psi, context A (identity)", ctx="A")
    scenario(vvp, "orthogonality test: prep B row 3, measure C", ctx="C", prep=("B", 3))
    scenario(vvp, "orthogonality test: prep B row 3, measure B", ctx="B", prep=("B", 3))
    hold_test(vvp)
    raw_capture_test(vvp)
    triangle_test(vvp)
    print(f"\n{'ALL CHECKS PASSED' if not FAILS else f'{len(FAILS)} CHECK(S) FAILED'}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()

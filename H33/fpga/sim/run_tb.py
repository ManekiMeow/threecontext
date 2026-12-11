"""Simulate h33_core with OUT1 looped back into IN1 and check it bit-exactly against a numpy model.

Each scenario configures the core through the real driver (sw/h33_pitaya.py, with a recording backend), runs the
Icarus Verilog testbench sim/tb_core.v, and checks:
  * OUT1 and OUT2 windows sample by sample against the model (templates, arcsin LUT, compensation, pre-emphasis);
  * the ring buffer: a against the model integrator, y against the model 18-bit MAC;
  * zero mean per window (compensation), probabilities y^2 / sum y^2 against |<b|psi>|^2;
  * sync position and width, hold behaviour, late counters.
Usage: python3 H33/fpga/sim/run_tb.py [test ...]    (exits non-zero on any failure; tests: see TESTS, default all)
Simulator: Icarus Verilog if iverilog is on PATH, else Vivado's xsim (XILINX_VIVADO, or the default install
folder); H33_SIM=iverilog or H33_SIM=xsim chooses.
"""
import math, os, shutil, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FPGA = os.path.dirname(HERE)
H33 = os.path.dirname(FPGA)
sys.path.insert(0, os.path.join(FPGA, "sw"))
sys.path.insert(0, H33)
import h33_pitaya as drv
import h33_tags
import h33

LOOP = 3
RTL = [os.path.join(FPGA, "rtl", f) for f in ("h33_core.v", "h33_in.v", "h33_mac.v", "h33_outch.v", "h33_tag.v", "h33_sdpram.v")]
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
def _vivado_bin():
    for d in (os.environ.get("XILINX_VIVADO"), r"C:\Xilinx\Vivado\2024.2", "/tools/Xilinx/Vivado/2024.2"):
        if d and os.path.isdir(os.path.join(d, "bin")):
            return os.path.join(d, "bin")
    return None


def _xtool(name):
    return os.path.join(_vivado_bin(), name + (".bat" if os.name == "nt" else ""))


def build():
    """Compile the testbench; returns (simulator, compiled design) for simulate()."""
    sim = os.environ.get("H33_SIM") or ("iverilog" if shutil.which("iverilog") else "xsim")
    tb = os.path.join(HERE, "tb_core.v")
    if sim == "iverilog":
        out = os.path.join(tempfile.gettempdir(), "h33_tb.vvp")
        subprocess.run(["iverilog", "-g2012", f"-Ptb_core.LOOP={LOOP}", "-o", out, "-s", "tb_core", tb] + RTL,
                       check=True)
        return sim, out
    if sim != "xsim" or _vivado_bin() is None:
        sys.exit(f"no simulator: iverilog is not on PATH and Vivado's xsim was not found (H33_SIM={sim!r})")
    d = os.path.join(tempfile.gettempdir(), "h33_xsim")
    os.makedirs(d, exist_ok=True)
    # (the options go through a file: the Windows .bat wrappers split arguments at '=')
    with open(os.path.join(d, "xelab.opt"), "w") as f:
        f.write(f"-generic_top LOOP={LOOP} -debug off -s h33_tb work.tb_core\n")
    for tool, args in (("xvlog", [tb] + RTL), ("xelab", ["-f", "xelab.opt"])):
        r = subprocess.run([_xtool(tool)] + args, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode:
            sys.exit(f"{tool} failed:\n{r.stdout}")
    print(f"(simulator: Vivado xsim, {_vivado_bin()})")
    return sim, d


def simulate(vvp, cmds, optics=False, plusargs=()):
    sim, design = vvp
    # xsim finds its compiled image only in the folder it was compiled in, so its runs take turns there
    d = tempfile.mkdtemp(prefix="h33_tb_") if sim == "iverilog" else design
    for f in ("trace.txt", "reads.txt"):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    with open(os.path.join(d, "cmds.txt"), "w") as f:
        f.write("\n".join(cmds) + "\n")
    args = (["+optics"] if optics else []) + list(plusargs)
    if sim == "iverilog":
        subprocess.run(["vvp", "-n", design] + args, cwd=d, check=True, stdout=subprocess.DEVNULL)
    else:
        with open(os.path.join(d, "xsim.opt"), "w") as f:              # (a file: the .bat splits at '=')
            f.write("".join(f"--testplusarg {a.lstrip('+')}\n" for a in args))
        r = subprocess.run([_xtool("xsim"), "h33_tb", "-R", "-f", "xsim.opt"], cwd=d, stdin=subprocess.DEVNULL,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode or "ERROR:" in r.stdout:
            sys.exit(f"xsim failed:\n{r.stdout}")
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


def setup(lut=False, pre=False, ctx="B", prep="psi", n_comp=4, tpl_out=None):
    rec = drv.Recorder()
    rp = drv.H33Pitaya(rec)
    rp.load_realization(os.path.join(H33, "H33_alt_balanced.npz"))
    rp.set_timing(in_delay=25 + drv.PIPE + LOOP, out1_off=0, tpl_out=tpl_out)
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


def sign_test(vvp):
    """dac1_neg / dac2_neg invert the output code bit by bit (-v - 1, a mirror about the DAC's mid-scale)."""
    print("\n[DAC sign flip (dac1_neg, dac2_neg)]")
    rp, rec, amps, luts = setup()
    rp.set_signs(dac1_neg=True, dac2_neg=True)
    rp.start()
    tr, reads = simulate(vvp, writes(rec) + [f"C {125 * 10}"])
    tpl = [drv.signed(rp.io.mem[drv.R["TPL_OUT"] + 4 * k], 16) for k in range(5)]
    n_comp = rp.io.mem[drv.R["NCOMP"]] & 7
    w1 = window(*compose(amps, tpl, None, n_comp), n_comp)
    f0 = frame_starts(tr, 25)
    got = series(tr, 1, f0[2] + rp.timing["out1_off"] + 6, 125 * 5)
    check(got is not None and np.array_equal(got, np.tile(-w1 - 1, 5)),
          "OUT1 with dac1_neg is the model inverted bit by bit (-v - 1), 5 windows")
    gaps = [series(tr, 2, f + rp.timing["out2_off"] + 6 + 20, 5) for f in f0[2:7]]   # window samples 20..24: dark
    check(all(g is not None and np.all(g == -1) for g in gaps),
          "OUT2 with dac2_neg: the dark gap of each window (samples 20..24) plays -1, the mirror of 0")


def hold_test(vvp):
    print("\n[hold on DIO1_P]")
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
    # armed again while held: the old done flag must go at once and the capture wait for the release
    cmds += ["H 1", "C 20", "W %05x 00000001" % drv.R["CAP"], "C 400", "R %05x" % drv.R["CAP"], "H 0", "C 300",
             "R %05x" % drv.R["CAP"]]
    tr, reads = simulate(vvp, cmds)
    cap = reads[drv.R["CAP"]]
    check(cap[0] & 0b100, "raw capture: done flag set")
    check((cap[1] & 0b101) == 0b001, f"raw capture armed while held: pending, the old done flag cleared "
          f"(CAP {cap[1]:#x})")
    check((cap[2] & 0b101) == 0b100, f"raw capture armed while held: done after the release (CAP {cap[2]:#x})")
    raw = np.array([[drv.signed(reads[drv.RAW + (f << 9) + (k << 2)][-1], 14) for k in range(125)]
                    for f in range(4)])
    d = drv.H33Pitaya.onset(raw)
    want = 25 + drv.PIPE + LOOP
    check(d == want, f"raw capture: pulse onset at frame sample {d} (expected 25 + {drv.PIPE} + {LOOP} = {want})")


def in_offset_test(vvp):
    """IN_OFF is subtracted from IN1 before adc_neg, the raw capture and the bins: with the ADC's offset written to
    IN_OFF, the raw capture and the ring's a are those of an ADC without offset, bit for bit (half-scale pulses,
    so that the offset does not push a sample into the ADC's rails)."""
    print("\n[IN1 offset register (IN_OFF)]")
    DC = -186

    def run(adc_off, in_off, neg=False):
        rp, rec, amps, luts = setup(tpl_out=[0.5, 0.5, 0.5, 0.5, 0])   # half scale: no sample near the rails
        rp.set_in_offset(in_off)
        rp.set_signs(adc_neg=neg)
        rp.start()
        cmds = writes(rec) + ["C 600", "W %05x 00000301" % drv.R["CAP"], "C 800", "R %05x" % drv.R["IN_OFF"]]
        cmds += ["R %05x" % (drv.RAW + (f << 9) + (k << 2)) for f in range(4) for k in range(125)]
        cmds += ["R %05x" % (drv.RING_A + (sl << 7) + (i << 2)) for sl in range(2, 6) for i in range(20)]
        tr, reads = simulate(vvp, cmds, plusargs=[f"+adc_off={adc_off}"])
        raw = np.array([drv.signed(reads[drv.RAW + (f << 9) + (k << 2)][-1], 14) for f in range(4) for k in range(125)])
        a = np.array([drv.signed(reads[drv.RING_A + (sl << 7) + (i << 2)][-1], 18) for sl in range(2, 6)
                      for i in range(20)])
        return raw, a, drv.signed(reads[drv.R["IN_OFF"]][-1], 14)

    raw0, a0, _ = run(0, 0)
    raw1, a1, _ = run(DC, 0)
    raw2, a2, rb = run(DC, DC)
    raw3, a3, _ = run(DC, DC, neg=True)
    check(rb == DC, f"IN_OFF reads back {rb} (wrote {DC}, sign extended)")
    check(np.array_equal(raw1, raw0 + DC) and not np.array_equal(a1, a0),
          f"without IN_OFF the ADC offset ({DC}) is in every raw sample and changes a")
    check(np.array_equal(raw2, raw0) and np.array_equal(a2, a0),
          "with IN_OFF = the ADC offset: raw capture and ring a equal those without offset, bit for bit")
    check(np.array_equal(raw3, -raw0), "with IN_OFF and adc_neg: the raw capture is -(adc - IN_OFF)")


def _in2_stream(tr):
    """IN2 from the first frame start on, as the tagger sees it: OUT2 delayed by LOOP + 1 (0 before the trace)."""
    f0 = frame_starts(tr, 25)
    t, dac2 = tr[:, 0], tr[:, 2]
    idx = np.arange(int(f0[0]), int(t[-1]) + 1) - (LOOP + 1) - int(t[0])
    return np.where(idx >= 0, dac2[np.clip(idx, 0, len(dac2) - 1)], 0)


def _tag_tuple(t_):
    """A decoded tag as emulate() gives it: (index from the first frame start, xa, xb, xc, xd, xp, xe)."""
    return (int((int(t_["frame"]) - 1) * 125 + int(t_["sample"])),) + tuple(
        int(t_[k]) for k in ("xa", "xb", "xc", "xd", "xp", "xe"))


def tagger_test(vvp):
    """The IN2 click tagger against h33_tags.emulate, tag for tag: OUT2 (y of psi in context B, with its
    compensation pulses) is looped back into IN2, so every pulse above the threshold is a click."""
    print("\n[click tagger on IN2 (OUT2 looped back)]")
    frames = 14
    for label, kw in (("threshold 800, re-arm 300", dict(level=800, rearm_level=300)),
                      ("negative pulses, threshold 600, re-arm 590", dict(level=600, rearm_level=590, negative=True)),
                      ("threshold 300, re-arm 200, hold-off 7", dict(level=300, rearm_level=200, holdoff=7)),
                      ("threshold 1, re-arm 1, hold-off 1", dict(level=1, rearm_level=1, holdoff=1))):
        rp, rec, amps, luts = setup()
        rp.set_tagger(**kw)
        rp.start()
        cmds = writes(rec) + [f"C {125 * frames}", "R %05x" % drv.R["TAG_CTRL"], "R %05x" % drv.R["TAG_THR"],
                              "R %05x" % drv.R["TAG_CNT"]]
        cmds += ["R %05x" % (drv.TAGS + (i << 2)) for i in range(drv.TAG_WORDS * 400)]
        tr, reads = simulate(vvp, cmds)
        st = rp.tagger_settings()
        # IN2 at frame sample k of frame n is OUT2 at trace time f0[n] + k - (LOOP + 1); before the trace it is 0
        x = _in2_stream(tr)
        want = h33_tags.emulate(x, st["threshold"], st["rearm"], st["holdoff"], st["negative"])
        n = reads[drv.R["TAG_CNT"]][-1]
        words = np.array([reads[drv.TAGS + (i << 2)][-1] for i in range(drv.TAG_WORDS * min(n, 400))],
                         dtype=np.uint32)
        tags, _ = h33_tags.decode(words)
        # tags of the frames that were complete when TAG_CNT was read (the run goes on a little after the trace)
        want = [w for w in want if w[0] < 125 * (frames - 1)]
        got = [_tag_tuple(t_) for t_ in tags[:len(want)]]
        ctrl = reads[drv.R["TAG_CTRL"]][-1]
        ok_regs = (ctrl & 3) == (1 | (2 if st["negative"] else 0)) and (ctrl >> 8) == st["holdoff"]
        bad = [k for k, (g, w) in enumerate(zip(got, want)) if g != w]
        check(ok_regs and n >= len(want) > 20 and n <= 400 and got == want,
              f"{label}: {len(want)} tags in {frames - 1} frames equal the model (frame, sample, xa, xb, xc, xd, "
              f"xp, xe); TAG_CNT {n}, clicks per frame {len(want) / (frames - 1):.1f}"
              + ("" if not bad else f"; first difference at tag {bad[0]}: {got[bad[0]]} != {want[bad[0]]}"))
    # clear: the count restarts and the next tag goes to slot 0
    rp, rec, amps, luts = setup()
    rp.set_tagger(level=800, rearm_level=300)
    rp.start()
    cmds = writes(rec) + [f"C {125 * 8}", "R %05x" % drv.R["TAG_CNT"]]
    n0 = len(rec.log)
    rp.set_tagger(level=800, rearm_level=300, enable=False)
    cmds += writes(rec)[n0:] + ["R %05x" % drv.R["TAG_CNT"], "C 300", "R %05x" % drv.R["TAG_CNT"]]
    tr, reads = simulate(vvp, cmds)
    c = reads[drv.R["TAG_CNT"]]
    check(c[0] > 10 and c[1] == 0 and c[2] == 0, f"clear and disable: TAG_CNT {c[0]} -> {c[1]}, and no tags while "
          f"disabled ({c[2]} after 300 cycles)")
    tagger_ring_test(vvp)


def tagger_ring_test(vvp, frames=None):
    """More than a ringful of tags, many of them 2 samples apart (the smallest spacing: one tag's second write is
    followed at once by the next tag's first): the slots on both sides of 0x80000 (slots 4095, 4096: the ring's two
    address regions) and the wrap from slot 8191 to slot 0 hold the model's tags. OUT2's template alternates in
    sign sample by sample, so that with threshold = re-arm level = 1 every other sample can click."""
    kw = dict(level=1, rearm_level=1, holdoff=0)
    rp, rec, amps, luts = setup(tpl_out=[1, -1, 1, -0.5, 1])      # (the input gain needs sum(tpl_out[:4]) != 0)
    rp.set_tagger(**kw)
    rp.start()
    st = rp.tagger_settings()
    if frames is None:      # clicks per frame of this setting, from the model on a short run
        tr, _ = simulate(vvp, writes(rec) + [f"C {125 * 8}"])
        x = _in2_stream(tr)
        cpf = sum(1 for w in h33_tags.emulate(x, st["threshold"], st["rearm"], st["holdoff"]) if 500 <= w[0] < 875) / 3
        frames = int(math.ceil((h33_tags.NTAGS + 300) / cpf)) + 4
    slots = [0, 1, 2, 4094, 4095, 4096, 4097, 8190, 8191]
    # stop before the reads, so that the ring stays as the trace left it
    cmds = writes(rec) + [f"C {125 * frames}", "W %05x 00000000" % drv.R["TAG_CTRL"], "R %05x" % drv.R["TAG_CNT"]]
    cmds += ["R %05x" % (drv.TAGS + 16 * k + 4 * w) for k in slots for w in range(drv.TAG_WORDS)]
    tr, reads = simulate(vvp, cmds)
    n = reads[drv.R["TAG_CNT"]][-1]
    want = h33_tags.emulate(_in2_stream(tr), st["threshold"], st["rearm"], st["holdoff"])
    ok, msg = True, []
    for k in slots:
        m = k + h33_tags.NTAGS * ((n - 1 - k) // h33_tags.NTAGS)       # the newest tag in slot k
        w = np.array([reads[drv.TAGS + 16 * k + 4 * j][-1] for j in range(drv.TAG_WORDS)], dtype=np.uint32)
        got = _tag_tuple(h33_tags.decode(w)[0][0])
        good = m < len(want) and got == want[m]
        ok &= good
        if not good:
            msg.append(f"slot {k} (tag {m}): {got} != {want[m] if m < len(want) else None}")
    gaps = np.diff([w[0] for w in want])
    gap, n2 = int(gaps.min()), int((gaps == 2).sum())
    # (the clicks of the few cycles between the end of the trace and the disabling write are not in the model)
    check(ok and len(want) <= n <= len(want) + 4 and n > h33_tags.NTAGS + 2 and gap == 2 and n2 > 1000,
          f"ring of {h33_tags.NTAGS} after {n} tags ({frames} frames, {n / frames:.1f} clicks per frame, {n2} of them "
          f"2 samples after the one before): slots {slots} (0x80000 between 4095 and 4096, the wrap after 8191) hold "
          f"the model's tags (TAG_CNT {n}, model {len(want)} in the trace)" + ("" if ok else "; " + "; ".join(msg[:3])))


def raw_capture_in2_test(vvp):
    print("\n[raw capture of IN2 (OUT2 looped back)]")
    rp, rec, amps, luts = setup()
    rp.start()
    cmds = writes(rec) + ["C 600"]
    n0 = len(rec.log)
    rp._ctrl(raw_in2=True)
    cmds += writes(rec)[n0:] + ["W %05x 00000301" % drv.R["CAP"], "C 800", "R %05x" % drv.R["CAP"],
                                "R %05x" % drv.R["CTRL"]]
    cmds += ["R %05x" % (drv.RAW + (f << 9) + (k << 2)) for f in range(4) for k in range(125)]
    tr, reads = simulate(vvp, cmds)
    check(reads[drv.R["CAP"]][-1] & 0b100, "raw IN2: done flag set")
    check(reads[drv.R["CTRL"]][-1] >> 14 & 1, "raw IN2: CTRL bit 14 reads back")
    raw = np.array([drv.signed(reads[drv.RAW + (f << 9) + (k << 2)][-1], 14) for f in range(4) for k in range(125)])
    # raw sample k of a frame is OUT2 at frame time k - (LOOP + 1): find that alignment in the trace (OUT2 repeats
    # every frame once y is steady, so several frame-spaced positions can match; all must be frame-aligned)
    dac2, t = tr[:, 2], tr[:, 0]
    f0 = set(frame_starts(tr, 25).tolist())
    hits = [i for i in range(len(dac2) - len(raw)) if np.array_equal(dac2[i:i + len(raw)], raw)]
    ok = len(hits) >= 1 and all((int(t[i]) + LOOP + 1) in f0 for i in hits)
    check(np.abs(raw).max() > 0 and ok, f"raw IN2: 4 frames equal OUT2 delayed by LOOP + 1 = {LOOP + 1} samples, "
          f"frame-aligned (max |x| {np.abs(raw).max()})")


def ring_freeze_test(vvp):
    """Two freezes with a run in between, as repeated capture() calls do: the ring must hold whole captures (y equal
    to the MAC of a in every slot) and RING_CNT must point at the newest one, in order."""
    print("\n[ring buffer: freeze, run, freeze again]")
    rp, rec, amps, luts = setup(ctx="C")
    rp.set_dc_balance(1, n_comp=4, enable=False)
    rp.triangle(out1=True, out2=False, period_frames=4000, amplitude=0.5)   # a different OUT1 level every frame
    rp.start()
    cap, cnt = drv.R["CAP"], drv.R["RING_CNT"]
    cmds = writes(rec) + [f"C {125 * 30}", "W %05x 00000002" % cap, "C 400", "R %05x" % cnt, "C 400",
                          "R %05x" % cnt, "W %05x 00000000" % cap, f"C {125 * 20}", "W %05x 00000002" % cap,
                          "C 400", "R %05x" % cnt]
    for slot in range(64):
        for i in range(20):
            cmds += ["R %05x" % (drv.RING_A + (slot << 7) + (i << 2)), "R %05x" % (drv.RING_Y + (slot << 7) + (i << 2))]
    tr, reads = simulate(vvp, cmds)
    n1, n1b, n2 = reads[cnt]
    check(n1 == n1b, f"ring: RING_CNT is stable while frozen ({n1}, {n1b})")
    check(19 <= n2 - n1 <= 22, f"ring: {n2 - n1} captures written during the 20-frame run between the freezes")
    A = {m: np.array([drv.signed(reads[drv.RING_A + ((m % 64) << 7) + (i << 2)][-1], 18) for i in range(20)])
         for m in range(n2 - 64, n2)}
    Y = {m: np.array([drv.signed(reads[drv.RING_Y + ((m % 64) << 7) + (i << 2)][-1], 16) for i in range(20)])
         for m in range(n2 - 64, n2)}
    C = np.round(rp.realization["bases"][rp.contexts["C"]] * 2.0 ** rp.slot_shift[rp.contexts["C"]]).astype(int)
    bad = [m for m in A if not np.array_equal(Y[m], mac(C, A[m], rp.y_shift))]
    check(not bad, f"ring: y = MAC(a) in all 64 slots (inconsistent ring indices: {bad[:6]})")
    # order: match each of the newest captures to the logged frame whose looped-back OUT1 window it integrated
    tpl_in = [drv.signed(rp.io.mem[drv.R["TPL_IN"] + 4 * k], 16) for k in range(5)]
    model = {}
    for j, f in enumerate(frame_starts(tr, 25)):
        w = series(tr, 1, f + rp.timing["out1_off"] + 6, 125)
        if w is not None:
            model[tuple(integrate(w[25:], tpl_in, rp.a_shift))] = (int(f), j)
    # (the newest capture is skipped: its OUT1 window spans the freeze write, when the trace is not logged)
    hit = [model.get(tuple(A[m])) for m in range(n2 - 18, n2 - 1)]
    times = [h[0] for h in hit if h is not None]
    check(None not in hit and all(np.diff(times) == 125), f"ring: the 17 captures before the newest are the frames "
          f"just before it, one per frame, oldest first ({sum(h is not None for h in hit)} of 17 matched)")


TESTS = ("scenarios", "sign", "hold", "raw", "raw_in2", "in_offset", "tagger", "ring_freeze", "triangle")


def main():
    which = sys.argv[1:] or TESTS
    unknown = [w for w in which if w not in TESTS]
    if unknown:
        sys.exit(f"unknown test(s) {unknown}; tests: {', '.join(TESTS)}")
    vvp = build()
    if "scenarios" in which:
        scenarios(vvp)
    for name, fn in (("sign", sign_test), ("hold", hold_test), ("raw", raw_capture_test),
                     ("raw_in2", raw_capture_in2_test), ("in_offset", in_offset_test), ("tagger", tagger_test),
                     ("ring_freeze", ring_freeze_test), ("triangle", triangle_test)):
        if name in which:
            fn(vvp)
    print(f"\n{'ALL CHECKS PASSED' if not FAILS else f'{len(FAILS)} CHECK(S) FAILED'}")
    sys.exit(1 if FAILS else 0)


def scenarios(vvp):
    scenario(vvp, "psi, context B, LUT off, pre-emphasis off", ctx="B")
    scenario(vvp, "psi, context C, arcsin LUT + pre-emphasis (digital loop)", ctx="C", lut=True, pre=True,
             p_tol=None)
    scenario(vvp, "psi, context C, optics model, no corrections", ctx="C", optics=True, frames=40, p_tol=None)
    scenario(vvp, "psi, context C, optics model, arcsin LUT + pre-emphasis", ctx="C", lut=True, pre=True,
             optics=True, frames=40, p_tol=2e-3)
    scenario(vvp, "psi, context A (identity)", ctx="A")
    scenario(vvp, "orthogonality test: prep B row 3, measure C", ctx="C", prep=("B", 3))
    scenario(vvp, "orthogonality test: prep B row 3, measure B", ctx="B", prep=("B", 3))
    # full OUT template: every sample of a window carries data, including the last one (k = 99, played on the
    # cycle the next window starts); alternating signs keep the compensation level in range
    scenario(vvp, "full template (1,1,1,1,1), all 20 bins on", ctx="B", tpl_out=[1, 1, 1, 1, 1],
             prep=[(-1) ** i * (1 - 0.03 * i) for i in range(20)])


if __name__ == "__main__":
    main()

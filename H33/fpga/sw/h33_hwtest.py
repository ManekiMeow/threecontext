"""Hardware test of the H33 image on a Red Pitaya, with OUT1 cabled to IN1 and OUT2 to IN2 (an electrical stand-in
for the optics: IM1 -> homodyne and IM2 -> detector). Runs on the board as root, after `fpgautil -b h33.bit.bin`:

    cd /root/h33 && python3 h33_hwtest.py [--realization H33_alt_balanced.npz] [--out hwtest.npz] [--linear 0.5]

Three kinds of result:
  * digital checks, which must hold exactly (register read-back, ring y = MAC(a) bit for bit, bypass y = a);
  * functional checks (clock and frame rate, hold, signs, delays in range, counters, OUT2 dark in acquire mode, the
    triangle scan, the arcsin table and the pre-emphasis seen through the cable);
  * analog figures, printed as "info": loop gain, linearity, and the probabilities y^2/sum y^2 against |<b|v>|^2.
    These depend on the converters and the cabling, not only on the FPGA. The DIO pins are not tested.
The waveforms are not compared with a fixed model of the cabling: a coax from OUT into the 1 MOhm HV input is not
terminated and rings (a 1 V step overshoots to ~3 V and rings at ~16 MHz for ~50 samples, with the stock image too).
Instead each OUT -> IN path is measured, one DAC sample (CH_AMP of full scale) at each of the 100 window positions,
with the baseline taken again every 20 positions (Channel). That every
position gives the same response, shifted, is itself a check of the playback (a sample dropped or misplaced anywhere
in the window shows); the averaged response then predicts what IN must show for psi, y, the triangle, the arcsin
table and the pre-emphasis, which are checked against it. With 50 Ohm terminations at IN1/IN2 the ringing goes away
and the same checks apply. Raw data go to the --out file.
The prediction holds for signals of moderate size only, so the waveform checks of psi, the triangle, the arcsin
table and the pre-emphasis run at LINEAR of full scale (--linear); full-scale figures are printed as info.
  * Unterminated, HV inputs (until 8 Dec): bins that swing between +-full scale ring to ~+-5 V on IN1 and the cabled
    converters respond nonlinearly: psi at full scale ~40 % RMS off the prediction, at half scale ~8 %, at a quarter
    ~3 % (the noise); the stock image shows the same (27 %). Use --linear 0.25.
  * 50 Ohm terminations, LV inputs (from 8 Dec): no ringing, but a full-scale DAC code arrives at ~0.98 of the ADC
    range and a 4-sample pulse overshoots by ~30 %, so full scale clips the ADC. LINEAR = 0.5. A full-scale single
    sample (an 8 ns full swing) is itself slightly slew-limited: a model built from it misses psi by 5.7 %, one built
    at a quarter of full scale by 1.2 %, hence CH_AMP.
The click tagger on IN2 (from ID 0x48330003; tags of 4 words with the samples xp..xe from ID 0x48330004) is tested
with the same OUT2 -> IN2 cable: every OUT2 pulse above the threshold is a "click" at a known frame sample, which the
tags must reproduce, and the six samples of each tag must be the raw capture's samples around it (see test_tagger).
IN1's DC offset (about -186 codes on LV) is measured with OUT1 dark and written to IN_OFF before the tests that use
IN1 (from ID 0x48330002); without it the offset enters every bin, because the input taps do not sum to zero.
"""
import argparse, math, time
import numpy as np
import h33_pitaya as drv
import h33_tags
from h33_pitaya import H33Pitaya, NBINS, FRAME, FS_AMP

RESULTS, DATA = [], {}
LINEAR = 0.5         # output scale of the waveform checks (0.25 for the unterminated HV cabling), see above
CH_AMP = 0.25        # amplitude of the single DAC samples that measure the OUT -> IN responses


def check(ok, msg):
    RESULTS.append((bool(ok), msg))
    print(("  ok    " if ok else "  FAIL  ") + msg, flush=True)
    return bool(ok)


def info(msg):
    print("  info  " + msg, flush=True)


def section(title):
    print(f"\n[{title}]", flush=True)


# ---------------------------------------------------------------------------------- bit-exact model (see sim/run_tb.py)
def sat(v, bits):
    return np.clip(v, -(1 << (bits - 1)), (1 << (bits - 1)) - 1)


def compose(amps, tpl, lut=None, n_comp=4):
    """DAC codes of one window's 100 data samples and its compensation level, as h33_outch computes them."""
    amps = np.asarray(amps, dtype=np.int64); tpl = np.asarray(tpl, dtype=np.int64)
    x = sat((amps[:, None] * tpl[None, :]) >> 15, 16).ravel()
    if lut is None:
        v = x >> 2
    else:
        idx = np.minimum(np.abs(x) >> 2, 8191)
        v = np.where(x < 0, -lut[idx], lut[idx])
    recip = {1: 209715, 2: 104858, 3: 69905, 4: 52429, 5: 41943}.get(n_comp, 0)
    return v.astype(np.int64), int(sat(-((int(v.sum()) * recip) >> 20), 14))


def window(v, comp, n_comp=4, comp_en=True):
    w = np.zeros(FRAME, dtype=np.int64)
    if comp_en:
        w[:5 * n_comp] = comp
    w[25:] = v
    return w


def preemph(stream, k, leak, acc0=0):
    out, acc = np.zeros(len(stream), dtype=np.int64), acc0
    for n, v in enumerate(stream):
        out[n] = sat(v + ((acc * k) >> 24), 14)
        acc = acc + int(v) - (acc >> leak)
    return out


def mac(C, a, y_shift):
    return sat((np.asarray(C, dtype=np.int64) @ np.asarray(a, dtype=np.int64)) >> y_shift, 16)


# ---------------------------------------------------------------------------------- helpers
def tpl_out(rp):
    return [drv.signed(rp.io.read32(drv.R["TPL_OUT"] + 4 * k), 16) for k in range(5)]


class Fit:
    """Fit of a frame-averaged raw capture (frames, 125) by a periodic 125-sample model window (DAC codes):
      plain: r = g * model[k - D] + c                       (D, g, c; residual rel)
      fir:   r = sum_j h_j * model[k - D - j] + c, j = -1..3 (absorbs the converters' bandwidth; residual rel_fir)
    Residuals are RMS relative to the RMS of the fitted signal. noise is the per-sample RMS over frames."""

    def __init__(self, raw, model, taps=(-1, 0, 1, 2, 3)):
        raw = np.asarray(raw, dtype=float)
        r, m0 = raw.mean(0), np.asarray(model, dtype=float)
        best = None
        for D in range(FRAME):
            A = np.stack([np.roll(m0, D), np.ones(FRAME)], 1)
            coef = np.linalg.lstsq(A, r, rcond=None)[0]
            e = float(np.sqrt(((r - A @ coef) ** 2).mean()))
            if best is None or e < best[3]:
                best = (D, float(coef[0]), float(coef[1]), e)
        self.D, self.g, self.c, e = best
        self.sig = float(np.sqrt(((self.g * m0) ** 2).mean()))
        self.rel = e / self.sig
        A = np.stack([np.roll(m0, self.D + j) for j in taps] + [np.ones(FRAME)], 1)
        coef = np.linalg.lstsq(A, r, rcond=None)[0]
        self.h, self.c_fir = coef[:-1], float(coef[-1])
        self.rel_fir = float(np.sqrt(((r - A @ coef) ** 2).mean())) / self.sig
        self.noise = float(raw.std(0).mean()) if len(raw) > 1 else float("nan")
        self.floor = self.noise / math.sqrt(len(raw)) / self.sig          # expected rel_fir from noise alone

    def __str__(self):
        return (f"g = {self.g:.5f} ADC LSB per DAC LSB, c = {self.c:+.1f} LSB, delay {self.D} samples; residual "
                f"{100 * self.rel:.2f} % (gain only), {100 * self.rel_fir:.2f} % (5-tap FIR, h = "
                f"{np.array2string(self.h / self.h.sum(), precision=3)}); noise {self.noise:.2f} LSB RMS per sample "
                f"(floor {100 * self.floor:.2f} %)")

    def tuple(self):
        return (self.D, self.g, self.c, self.rel, self.rel_fir, self.noise)


class Channel:
    """Measured periodic response of one OUT -> IN path (DAC, cable, ADC), for a cabling that rings or is band
    limited: a 5-tap filter cannot describe an unterminated cable into the 1 MOhm HV input (a 1 V step overshoots to
    ~3 V and rings at ~16 MHz for ~50 samples, with the stock image as well), but the chain stays linear and time
    invariant, so it is measured instead of modelled.
      resp[k]  the frame-averaged IN frame minus `base` for one DAC sample (per DAC LSB) at frame sample pos[k];
      h        their average, aligned to frame sample 0 (h[n] = response at frame sample n to a unit sample at 0);
      dev[k]   RMS(resp[k] aligned - h) / RMS(h): time invariance, i.e. every window position plays the same;
      noise[k] the part of dev[k] expected from the ADC noise alone (noise: RMS per sample of resp[k], scalar or
               one per position); tol[k] = 5 % + 3 noise[k] is what the checks allow.
    predict(w, off) is the IN frame expected for a periodic DAC window w (125 codes) starting at frame sample off."""

    def __init__(self, resp, pos, base, noise):
        self.base, self.pos = np.asarray(base, float), list(pos)
        H = np.array([np.roll(r, -p) for r, p in zip(resp, pos)])
        self.h = H.mean(0)
        rms = float(np.sqrt((self.h ** 2).mean()))
        self.dev = np.sqrt(((H - self.h) ** 2).mean(1)) / rms
        self.noise = np.broadcast_to(np.asarray(noise, float) / rms, self.dev.shape)
        self.tol = 0.05 + 3 * self.noise
        self.gain = float(self.h.sum())             # DC gain, ADC LSB per DAC LSB
        self.delay = int(np.argmax(np.abs(self.h)))

    def predict(self, w, off=0):
        x = np.roll(np.asarray(w, float), off)
        return self.base + np.real(np.fft.ifft(np.fft.fft(x) * np.fft.fft(self.h)))

    def residual(self, raw, w, off=0):
        """RMS(IN - prediction) / RMS(predicted signal) for a raw capture (frames, 125)."""
        p = self.predict(w, off)
        r = np.asarray(raw, float).mean(0)
        return float(np.sqrt(((r - p) ** 2).mean()) / np.sqrt(((p - self.base) ** 2).mean()))

    def residual_dc(self, raw, w, off=0):
        """residual() with a DC term c (DAC codes) added to w and fitted; returns (residual, c)."""
        r = np.asarray(raw, float).mean(0)
        c = float((r - self.predict(w, off)).mean() / self.gain)
        return self.residual(raw, np.asarray(w, float) + c, off), c

    def __str__(self):
        worst = int(np.argmax(self.dev / self.tol))
        return (f"DC gain {self.gain:.5f} ADC LSB per DAC LSB, peak at {self.delay} samples, peak/DC "
                f"{np.abs(self.h).max() / abs(self.gain):.2f}; time invariance over {len(self.pos)} positions: "
                f"median {100 * np.median(self.dev):.2f} % (noise alone ~{100 * np.median(self.noise):.2f} %), "
                f"closest to its limit {100 * self.dev[worst]:.2f} % of {100 * self.tol[worst]:.1f} % at frame "
                f"sample {self.pos[worst]}")

    def invariant(self):
        return bool(np.all(self.dev < self.tol))


def unit_window(amps, tpl):
    """DAC window (float, no compensation) for amplitudes `amps` and template weights `tpl` (Q1.15), unrounded."""
    x = np.outer(np.asarray(amps, float), np.asarray(tpl, float)).ravel() / 32768.0 / 4.0
    return np.concatenate([np.zeros(25), x])


def bins_from_raw(raw, start, offset, tpl=(1, 1, 1, 1, 0)):
    """Integrate a frame-averaged raw capture in 20 bins of 5 samples from frame sample `start` (circular)."""
    r = np.asarray(raw, dtype=float).mean(0) - offset
    idx = (start + np.arange(100)) % FRAME
    return (r[idx].reshape(NBINS, 5) * np.asarray(tpl, float)[None, :]).sum(1)


def probs(y):
    y = np.asarray(y, dtype=float)
    return y ** 2 / (y ** 2).sum(-1, keepdims=True)


def theory(rp, ctx, vec):
    U = rp.realization["bases"][rp.contexts[ctx]]
    vec = np.asarray(vec, dtype=float)
    return (U @ vec) ** 2 / (vec @ vec)


def coeffs(rp, ctx):
    slot = rp.contexts[ctx]
    return np.round(rp.realization["bases"][slot] * 2.0 ** rp.slot_shift[slot]).astype(np.int64)


# ---------------------------------------------------------------------------------- tests
def test_identity(rp):
    section("identity, clock, registers")
    idv = rp.r("ID")
    check(idv == drv.ID_VALUE, f"ID = {idv:#010x}")
    st = rp.status()
    check(st["pll_locked"], f"PLL locked (status {st})")
    good = True
    for name, val in (("IN_DELAY", 77), ("SYNC", 0x0A19), ("OUT_OFF", 0x3405), ("TRI_STEP", 0x1234),
                      ("TRI_AMP", 0x5A5A), ("PRE_K1", 0x2ABCD), ("PRE_K2", 0x15432), ("PRE_LEAK", 13),
                      ("NCOMP", 0x0503), ("SHIFTS", 0x2A11), ("SEL", 0x0302), ("IN_OFF", 0x1F46),
                      ("TAG_THR", 0x12340ABC), ("TAG_CTRL", 0x2A02)):
        rp.w(name, val)
        got = rp.r(name)
        good &= check(got == val, f"{name} reads back {got:#x} (wrote {val:#x})")
    for k, val in enumerate((0x1234, 0x8001, 0x7FFF, 0x0000, 0xFFFF)):
        rp.io.write32(drv.R["TPL_IN"] + 4 * k, val)
        good &= rp.io.read32(drv.R["TPL_IN"] + 4 * k) == val
    for i in range(NBINS):
        rp.io.write32(drv.PREP + (3 << 7) + (i << 2), (0x1111 * (i + 1)) & 0xFFFF)
    prep_ok = all(rp.io.read32(drv.PREP + (3 << 7) + (i << 2)) == (0x1111 * (i + 1)) & 0xFFFF for i in range(NBINS))
    check(prep_ok, "prep vector slot 3 reads back")
    # back to the reset values that the setup below does not set again
    for name, val in (("TRI_STEP", 64), ("TRI_AMP", 32767), ("PRE_K1", 42196), ("PRE_K2", 42196), ("PRE_LEAK", 16),
                      ("SEL", 0), ("IN_OFF", 0), ("TAG_CTRL", 0)):
        rp.w(name, val)


def test_frames(rp):
    section("frame rate and soft hold")
    rp.stop()
    n0 = rp.r("FRAME_CNT"); time.sleep(0.2); n1 = rp.r("FRAME_CNT")
    check(n0 == n1, f"held: frame counter stands still ({n0}, {n1})")
    rp.start()
    t0, c0 = time.monotonic(), rp.r("FRAME_CNT")
    time.sleep(2.0)
    t1, c1 = time.monotonic(), rp.r("FRAME_CNT")
    rate = (c1 - c0) / (t1 - t0)
    DATA["frame_rate"] = rate
    check(abs(rate / 1e6 - 1) < 2e-3, f"frame rate {rate / 1e6:.5f} MHz (1 MHz = 125 MHz / 125; Linux timing ~1e-3)")
    hs = rp.hold_status()
    info(f"DIO1_P reads {int(hs['dio1_p'])}, hold events {hs['hold_events']} (pin not tested; pulled down = run)")
    rp.stop()
    try:
        rp.capture_raw(1, timeout=0.2)
        check(False, "held: a raw capture does not complete")
    except TimeoutError:
        check(True, "held: a raw capture does not complete")
    rp.w("CAP", 0)                       # disarm
    rp.start()


def setup(rp, path):
    rp.stop()
    rp.load_realization(path)
    rp.set_timing()
    rp.set_dc_balance(1, n_comp=4, preemphasis_tau=None)
    rp.set_dc_balance(2, n_comp=4, preemphasis_tau=None)
    rp._ctrl(lut1=False, lut2=False, tri1=False, tri2=False, adc_neg=False, dac1_neg=False, dac2_neg=False)
    rp.mode("run")
    rp.interferometer("B")
    rp.prepare("psi")
    rp.start()
    time.sleep(0.01)
    rp.clear_counters()


def test_in_offset(rp):
    section("IN1 offset (IN_OFF)")
    off, sd = rp.measure_in_offset()
    DATA["in_offset"] = off
    info(f"IN1 dark: mean {off:.2f} codes, RMS noise {sd:.2f} codes; IN_OFF = {rp.in_offset()}")
    # check in the state it was measured in: OUT1 dark (prep 0), OUT2 playing y. IN1's level depends on whether OUT2
    # plays at all (about +6 codes for any nonzero output, whatever its size: the DAC's data lines, not its signal)
    keep = rp.prep_amps
    _write_prep_raw(rp, np.zeros(NBINS))
    _settle()
    m = np.mean([rp.capture_raw(16).astype(float).mean() for _ in range(3)])
    _write_tpl_raw(rp, [0] * 5)                       # both outputs silent
    _settle()
    m0 = np.mean([rp.capture_raw(16).astype(float).mean() for _ in range(3)])
    rp._write_tpl_out()
    _write_prep_raw(rp, keep)
    _settle()
    DATA["in_offset_residual"], DATA["in_offset_residual_out2_silent"] = m, m0
    info(f"with both outputs silent instead, IN1 reads {m0:+.2f} codes (OUT2's activity shifts IN1 by {m - m0:+.2f})")
    check(abs(m) < 3.0, f"with IN_OFF set, IN1 reads {m:+.2f} codes when OUT1 is dark (within 3 codes of 0: the "
          "baseline wanders by a few codes between captures)")


# ---------------------------------------------------------------------------------- channel measurements
def _write_tpl_raw(rp, tpl):
    for k, t in enumerate(tpl):
        rp.io.write32(drv.R["TPL_OUT"] + 4 * k, drv.s(int(t), 16))


def _write_prep_raw(rp, amps):
    for i, a in enumerate(amps):
        rp.io.write32(drv.PREP + (i << 2), drv.s(int(a), 16))


def _bare(rp, mode):
    """Held, then: no compensation, pre-emphasis, table or triangle, the given mode, OUT1 silent; then running."""
    rp.stop()
    rp._ctrl(comp1=False, comp2=False, pre1=False, pre2=False, lut1=False, lut2=False, tri1=False, tri2=False)
    rp.mode(mode)
    _write_prep_raw(rp, np.zeros(NBINS))
    _write_tpl_raw(rp, [0] * 5)
    rp.start()
    time.sleep(1e-3)


def restore(rp, prep="psi"):
    """Back to the experiment's settings after a measurement: templates, compensation on, run mode, `prep`."""
    rp.stop()
    t = rp.timing
    rp.set_timing(in_delay=t["in_delay"], out1_off=t["out1_off"], out2_off=t["out2_off"])
    rp._ctrl(comp1=True, comp2=True, tri1=False, tri2=False)
    rp.mode("run")
    rp.prepare(prep)
    rp.start()
    time.sleep(1e-3)


def _settle():
    time.sleep(2e-5)          # a new prep reaches the DAC within 2 frames (the engine composes one window ahead)


def _out_scale(rp, g):
    """Scale both output templates to g of full scale (rp.out_gain), keeping the input gain matched."""
    rp.stop()
    rp.out_gain = g
    rp._write_tpl_out()
    rp._set_input_gain()
    rp.start()
    time.sleep(1e-3)


def _baseline(rp, ch=1):
    """IN frame (mean, mean std per sample) with OUT dark: template and prep zero."""
    _write_tpl_raw(rp, [0] * 5)
    _write_prep_raw(rp, np.zeros(NBINS))
    _settle()
    b = rp.capture_raw(16, ch=ch).astype(float)
    return b.mean(0), float(b.std(0).mean())


def measure_channel1(rp, frames=16):
    """OUT1 -> IN1: one DAC sample of +-CH_AMP at each of the 100 data positions of the window, OUT2 dark. Each
    position is captured with +a and then -a, and the response is half the difference: the ADC baseline wanders by
    a few LSB between captures (1.5 % of the response's area per LSB), and it cancels in the difference, as does
    the small part of the response that is even in the sign (1-2 %). The baseline itself (for predictions) is taken
    before and after each group of 20 positions."""
    _bare(rp, "acquire")
    off = rp.timing["out1_off"]
    a = int(round(CH_AMP * FS_AMP))
    unit = int(compose([a], [FS_AMP, 0, 0, 0, 0])[0][0])            # DAC code of one sample
    resp, pos, bases, sd = [], [], [], []
    for s_ in range(5):
        b0, sd0 = _baseline(rp)
        _write_tpl_raw(rp, [FS_AMP if k == s_ else 0 for k in range(5)])
        for j in range(NBINS):
            r = []
            for sign in (1, -1):
                amps = np.zeros(NBINS, int); amps[j] = sign * a
                _write_prep_raw(rp, amps)
                _settle()
                r.append(rp.capture_raw(frames).astype(float).mean(0))
            resp.append((r[0] - r[1]) / (2 * unit))
            pos.append((off + 25 + 5 * j + s_) % FRAME)
        b1, sd1 = _baseline(rp)
        bases += [b0, b1]
        sd += [sd0, sd1]
    noise = float(np.mean(sd)) / math.sqrt(2 * frames) / unit
    return Channel(resp, pos, np.mean(bases, 0), noise)


def measure_channel2(rp, frames=16, y_shift=16, reps=2):
    """OUT2 -> IN2. OUT2 cannot be written directly, but in bypass mode it plays y = a (y_shift 16): one sample on
    OUT1 in bin j0 (template e_s, input template all ones) gives a known y, mostly in bins j0, j0 + 1 (IN1 rings).
    For each s the captures X = V R give the responses R to a unit DAC sample at positions 5 j + s (V: the DAC codes
    OUT2 played, from y), by least squares. Each scan is taken `reps` times: the residual of the overdetermined
    system then measures the noise (of the ADC and of y itself), which sets the tolerance at each position.
    The IN1 bins are aligned to the measured arrival of OUT1's bin 0 for the measurement (and set back after it): with
    the in_delay that is best for psi, sample 0 of every bin can fall into the previous IN1 bin, so that y of the last
    bin is hardly excited for s = 0 and its response there would be mostly noise."""
    t0 = dict(rp.timing)
    rp.stop()
    rp.set_timing(in_delay=DATA.get("in_delay_measured", t0["in_delay"]), out1_off=t0["out1_off"],
                  out2_off=t0["out2_off"])
    _bare(rp, "acquire")
    off2 = rp.timing["out2_off"]
    bases = []
    rp.mode("bypass")
    rp.w("SHIFTS", rp.a_shift | (y_shift << 8))
    for k in range(5):
        rp.io.write32(drv.R["TPL_IN"] + 4 * k, drv.s(round(rp.alpha * FS_AMP), 16))
    resp, pos, conds, amp, noise = [], [], [], [], []
    for s_ in range(5):
        tpl = [FS_AMP if k == s_ else 0 for k in range(5)]
        rp.mode("acquire")                                  # baseline again for each group (ADC offset drift)
        _write_prep_raw(rp, np.zeros(NBINS))
        _settle()
        base = rp.capture_raw(16, ch=2).astype(float).mean(0)
        bases.append(base)
        rp.mode("bypass")
        _write_tpl_raw(rp, tpl)
        V, X = [], []
        for j0 in list(range(NBINS)) * reps:
            vx = []
            for sign in (1, -1):                            # +- pairs: the baseline drift cancels (see channel 1)
                amps = np.zeros(NBINS, int); amps[j0] = sign * FS_AMP
                _write_prep_raw(rp, amps)
                _settle()
                _, y = rp.capture(8, settle=5e-5)
                ym = np.round(y.astype(float).mean(0)).astype(np.int64)
                raw = rp.capture_raw(frames, ch=2).astype(float)
                vx.append((compose(ym, tpl)[0].reshape(NBINS, 5)[:, s_].astype(float), raw.mean(0)))
            V.append(vx[0][0] - vx[1][0])
            X.append(vx[0][1] - vx[1][1])
        V, X = np.array(V, float), np.array(X)
        R = np.linalg.lstsq(V, X, rcond=None)[0]
        P = np.linalg.pinv(V)
        sx = math.sqrt(((X - V @ R) ** 2).sum() / ((len(V) - NBINS) * FRAME))   # per difference of two captures
        conds.append(float(np.linalg.cond(V)))
        amp.append(float(np.abs(np.diag(V)).mean()) / 2)       # V holds differences of +- pairs
        for j in range(NBINS):
            resp.append(R[j]); pos.append((off2 + 25 + 5 * j + s_) % FRAME)
            noise.append(sx * float(np.linalg.norm(P[j])))
    ch = Channel(resp, pos, np.mean(bases, 0), noise)
    ch.cond, ch.amp = max(conds), float(np.mean(amp))
    rp.stop()
    rp.set_timing(in_delay=t0["in_delay"], out1_off=t0["out1_off"], out2_off=t0["out2_off"])
    return ch


def test_out1(rp):
    section("OUT1 -> IN1: delay, sign, response at every window position")
    d = rp.measure_in_delay()
    DATA["in_delay_measured"] = d
    check(25 + drv.PIPE <= d <= 25 + drv.PIPE + 30, f"pulse in bin 0 arrives at frame sample {d} "
          f"({d - 25 - drv.PIPE} samples outside the core)")
    ch = measure_channel1(rp)
    if ch.gain < 0:
        info("negative loop gain: setting adc_neg (the IN1 sign) and measuring again")
        rp.set_signs(adc_neg=True)
        ch = measure_channel1(rp)
    info(f"OUT1 -> IN1: {ch}")
    DATA["ch1_h"], DATA["ch1_dev"], DATA["ch1_base"] = ch.h, ch.dev, ch.base
    check(ch.gain > 0, f"loop gain is positive ({ch.gain:.5f})")
    check(ch.invariant(), f"OUT1 plays a sample the same way at all 100 window positions (time invariance: worst "
          f"{100 * ch.dev.max():.2f} %, limit {100 * ch.tol.min():.1f} %)")
    restore(rp)
    off = rp.timing["out1_off"]
    raw = rp.capture_raw(16)
    w = window(*compose(rp.prep_amps, tpl_out(rp)))
    res_fs = ch.residual(raw, w, off)
    DATA["raw_in1_psi"] = raw
    _out_scale(rp, LINEAR)
    raw_l = rp.capture_raw(16)
    w_l = window(*compose(rp.prep_amps, tpl_out(rp)))
    res = ch.residual(raw_l, w_l, off)
    DATA["raw_in1_psi_linear"] = raw_l
    _out_scale(rp, 1.0)
    info(f"psi window with compensation, predicted from the measured response: residual {100 * res:.2f} % at "
         f"{LINEAR:g} of full scale (a plain gain/offset/delay fit leaves {100 * Fit(raw_l, w_l).rel:.0f} %); at full "
         f"scale {100 * res_fs:.1f} %, the cabling's large-signal nonlinearity")
    check(res < 0.05, f"OUT1 waveform (psi + compensation, at {LINEAR:g} of full scale) seen on IN1 matches the "
          f"prediction within 5 % RMS")
    wm = raw.astype(float).mean(0) - ch.base
    info(f"window mean on IN1 about the baseline: {wm.mean():+.2f} LSB (compensation makes it ~0; peak "
         f"{np.abs(wm).max():.0f} LSB)")
    check(abs(wm.mean()) < 0.02 * np.abs(wm).max(), "DC balance: the window mean is below 2 % of the peak")
    return ch


def test_matrix(rp, label, ctx, prep, frames=64):
    rp.interferometer(ctx)
    amps = rp.prepare(prep)
    vec = rp.realization["state"] if isinstance(prep, str) else (
        rp.realization["bases"][rp.contexts[prep[0]]][prep[1]] if isinstance(prep, tuple) else np.asarray(prep))
    a, y = rp.capture(frames)
    C = coeffs(rp, ctx)
    exact = sum(np.array_equal(y[f], mac(C, a[f], rp.y_shift)) for f in range(frames))
    check(exact == frames, f"{label}: ring y = MAC(a) bit for bit in {exact}/{frames} frames")
    p_th = theory(rp, ctx, vec)
    p_f = probs(y)
    p_mean = probs(y.astype(float).mean(0))
    err = np.abs(p_mean - p_th).max()
    spread = p_f.std(0).max()
    info(f"{label}: max |p - p_th| = {err:.2e} (frame-averaged y), frame-to-frame std of p up to {spread:.1e}, "
         f"|a|_2 = {np.linalg.norm(a.mean(0)):.0f}, max |y| = {np.abs(y).max()}")
    DATA[f"a_{label}"], DATA[f"y_{label}"], DATA[f"pth_{label}"] = a, y, p_th
    return err, a, y, p_th


def test_compute(rp):
    section("input calibration and the matrix multiply")
    lg = rp.calibrate_input()
    info(f"loop gain {lg:.4g}; a_shift {rp.a_shift}, alpha {rp.alpha:.4f}, y_shift {rp.y_shift}")
    a, _ = rp.capture(64)
    norm = np.linalg.norm(a.astype(float), axis=1)
    check(np.abs(a).max() < 131071 and abs(norm.mean() / rp.a_target - 1) < 0.1,
          f"|a|_2 = {norm.mean():.0f} (target {rp.a_target}), max |a| = {np.abs(a).max()} (18 bit)")
    v = rp.realization["state"] / np.linalg.norm(rp.realization["state"])
    am = a.astype(float).mean(0); am /= np.linalg.norm(am)
    info(f"a vs psi: cosine {am @ v:.6f}, max |a/|a| - psi/|psi|| = {np.abs(am - v).max():.2e}, frame-to-frame "
         f"noise of a {a.std(0).mean():.0f} ({100 * a.std(0).mean() / norm.mean():.2f} % of |a|)")
    errs = {}
    for ctx in ("A", "B", "C"):
        errs[ctx] = test_matrix(rp, f"psi, context {ctx}", ctx, "psi")[0]
    for ctx in ("B", "C"):
        errs["B3/" + ctx] = test_matrix(rp, f"prep B row 3, context {ctx}", ctx, ("B", 3))[0]
    rp.interferometer("B"); rp.prepare("psi")
    return errs


def test_in_delay_scan(rp, d0):
    section("in_delay scan around the measured value")
    out = []
    for d in range(d0 - 2, d0 + 3):
        rp.set_timing(in_delay=d)
        rp.prepare("psi")
        rp.calibrate_input()
        a, y = rp.capture(64)
        err = np.abs(probs(y.astype(float).mean(0)) - theory(rp, "B", rp.realization["state"])).max()
        out.append((d, err))
        info(f"in_delay {d}: max |p - p_th| = {err:.2e} (psi, context B), |a|_2 = {np.linalg.norm(a.mean(0)):.0f}")
    best = min(out, key=lambda t: t[1])[0]
    DATA["in_delay_scan"] = np.array(out)
    rp.set_timing(in_delay=best)
    rp.prepare("psi"); rp.calibrate_input()
    info(f"using in_delay {best}")
    return best


def test_bypass(rp):
    section("bypass mode (y = a)")
    rp.mode("bypass")
    a, y = rp.capture(64)
    want = sat((a.astype(np.int64) * 65536) >> rp.y_shift, 16)
    check(np.array_equal(y, want), f"y = sat16(a * 2^16 >> {rp.y_shift}) bit for bit in all 64 frames")
    rp.mode("run")


def test_out2(rp):
    section("OUT2 -> IN2 (raw capture of IN2): response at every window position, y waveform")
    ch = measure_channel2(rp)
    info(f"OUT2 -> IN2 (from bypass-mode y, DAC codes ~{ch.amp:.0f}, worst condition number {ch.cond:.1f}): {ch}")
    DATA["ch2_h"], DATA["ch2_dev"], DATA["ch2_base"] = ch.h, ch.dev, ch.base
    check(ch.gain > 0, f"OUT2 -> IN2 gain is positive ({ch.gain:.5f})")
    check(ch.invariant(), f"OUT2 plays a sample the same way at all 100 window positions (time invariance within "
          f"5 % + 3 x its noise at each position; median {100 * np.median(ch.dev):.2f} %)")
    restore(rp)
    rp.interferometer("B"); rp.prepare("psi")
    a, y = rp.capture(64)
    ym = np.round(y.astype(float).mean(0)).astype(np.int64)
    raw2 = rp.capture_raw(16, ch=2)
    DATA["raw_in2_psi_B"], DATA["y_for_raw_in2"] = raw2, y
    w2 = window(*compose(ym, tpl_out(rp)))
    res = ch.residual(raw2, w2, rp.timing["out2_off"])
    info(f"y of psi in context B (out2_off {rp.timing['out2_off']}), predicted from the measured response: "
         f"residual {100 * res:.2f} % (a plain gain/offset/delay fit leaves {100 * Fit(raw2, w2).rel:.0f} %)")
    check(res < 0.05, "OUT2 waveform (y + compensation) seen on IN2 matches the prediction within 5 % RMS")
    p_th = theory(rp, "B", rp.realization["state"])
    info(f"probabilities from y: max |p - p_th| = {np.abs(probs(y.astype(float).mean(0)) - p_th).max():.2e} "
         f"(through the ringing IN1, not the optics)")
    rp.mode("acquire")
    time.sleep(1e-3)
    dark = rp.capture_raw(16, ch=2).astype(float).mean(0) - ch.base
    sig = float(np.sqrt(((ch.predict(w2, rp.timing["out2_off"]) - ch.base) ** 2).mean()))
    rms = float(np.sqrt((dark ** 2).mean()))
    check(rms < 0.05 * sig, f"acquire mode: OUT2 is dark (IN2 RMS {rms:.2f} LSB about the baseline, "
          f"{100 * rms / sig:.1f} % of the y signal RMS {sig:.1f} LSB)")
    rp.mode("run")


def _stream_basis(ch, w, off, nframes, first=-2):
    """IN responses (nframes x 125, flattened) to window w played in frame f, for f = first .. nframes - 1 (one
    column each), using the measured response as a linear (not periodic) filter of 125 taps."""
    T = nframes * FRAME
    cols = []
    for f in range(first, nframes):
        x = np.zeros(T + 3 * FRAME)
        st = (f - first) * FRAME + off
        x[st:st + FRAME] = w
        cols.append(np.convolve(x, ch.h)[(-first) * FRAME:(-first) * FRAME + T])
    return np.stack(cols, 1)


def test_triangle(rp, ch):
    section(f"triangle scan on OUT1 (amplitude {LINEAR:g} of full scale)")
    restore(rp)
    rp.triangle(out1=True, period_frames=40, amplitude=LINEAR)
    time.sleep(1e-3)
    raw = rp.capture_raw(16)
    tri_step, tri_amp = rp.r("TRI_STEP"), rp.r("TRI_AMP")
    rp.triangle(out1=False)
    DATA["raw_triangle"] = raw
    # one unknown level per frame, bins (-1)^j L: fit the 16 captured frames (and the two before, whose ringing
    # reaches into them) with the measured response
    w = unit_window([(-1) ** j for j in range(NBINS)], tpl_out(rp))
    B = _stream_basis(ch, w, rp.timing["out1_off"], 16)
    r = raw.astype(float).ravel() - np.tile(ch.base, 16)
    L = np.linalg.lstsq(B, r, rcond=None)[0]
    res = float(np.sqrt(((r - B @ L) ** 2).mean()) / np.sqrt(((B @ L) ** 2).mean()))
    lev = L[2:]
    DATA["triangle_levels"] = lev
    info(f"levels fitted per frame (amplitude units, full scale {FS_AMP}): {np.round(lev).astype(int).tolist()}")
    check(res < 0.05, f"triangle: every frame is one level with bins alternating in sign (residual {100 * res:.2f} %)")
    step = np.abs(np.diff(lev))
    good = np.abs(step / tri_step - 1) < 0.05
    check(good.sum() >= 13, f"triangle: one step of TRI_STEP = {tri_step} per frame, {good.sum()} of 15 steps "
          f"within 5 % (a turn at +-{tri_amp} gives a shorter step)")
    check(np.abs(lev).max() <= tri_amp * 1.03, f"triangle: levels within +-TRI_AMP ({np.abs(lev).max():.0f})")
    restore(rp)


def test_linearity(rp, ch):
    section("DAC -> ADC linearity on OUT1 -> IN1 (flat windows, 9 levels)")
    _bare(rp, "acquire")
    _write_tpl_raw(rp, [FS_AMP] * 5)
    off = rp.timing["out1_off"]
    region = (off + 25 + ch.delay + 20 + np.arange(60)) % FRAME      # well inside the 100-sample plateau
    dac, adc = [], []
    for L in np.linspace(-1, 1, 9):
        amp = int(round(L * FS_AMP))
        _write_prep_raw(rp, np.full(NBINS, amp))
        _settle()
        raw = rp.capture_raw(8).astype(float)
        dac.append(float(compose([amp], [FS_AMP] * 5)[0][0]))
        adc.append(float((raw.mean(0) - ch.base)[region].mean()))
    dac, adc = np.array(dac), np.array(adc)
    p = np.polyfit(dac, adc, 1)
    inl = adc - np.polyval(p, dac)
    DATA["linearity"] = np.stack([dac, adc])
    span = adc.max() - adc.min()
    info(f"plateau = {p[0]:.5f} * DAC {p[1]:+.2f} LSB; worst deviation from the line {np.abs(inl).max():.2f} LSB "
         f"= {100 * np.abs(inl).max() / span:.2f} % of the span {span:.0f} LSB")
    check(np.abs(inl).max() < 0.01 * span, "linearity within 1 % of the span over 9 levels from -FS to +FS")
    restore(rp)


def test_corrections(rp, ch):
    section("arcsin table and pre-emphasis on OUT1, seen through the cable")
    # exaggerated settings, so that the effect stands well above the converters' own errors (the experiment's
    # v_fs = 0.5 V and tau = 3.18 us change the waveform by only a few %). The table is tested on the 20-level ramp:
    # psi has a single magnitude on its 9 points, so any table would look like a gain change.
    off = rp.timing["out1_off"]
    restore(rp, np.linspace(-1, 1, NBINS))
    _out_scale(rp, LINEAR)                  # the ramp at LINEAR of full scale: the table's lower part
    w_plain = window(*compose(rp.prep_amps, tpl_out(rp)))
    lut = rp.set_lut(1, vpi=3.0, v_fs=2.9)
    time.sleep(1e-3)
    raw = rp.capture_raw(16)
    w_lut = window(*compose(rp.prep_amps, tpl_out(rp), lut=lut))
    r_lut, r_plain = ch.residual(raw, w_lut, off), ch.residual(raw, w_plain, off)
    info(f"arcsin table (v_fs 2.9 V, V_pi 3 V) on OUT1, ramp at {LINEAR:g} of full scale: residual "
         f"{100 * r_lut:.2f} % against the table's prediction, {100 * r_plain:.2f} % against the plain one")
    check(r_lut < 0.05 and r_lut < 0.5 * r_plain, "arcsin table: IN1 follows the predistorted waveform")
    rp._ctrl(lut1=False)
    _out_scale(rp, 1.0)
    rp.prepare([1] * 10 + [-1] * 10)        # long runs of one sign: a large running sum, hence a clear pre-emphasis
    tau = 1.1e-6                            # the shortest the core takes is 1.024 us (PRE_K is signed 18 bit)
    rp.set_dc_balance(1, n_comp=4, preemphasis_tau=tau)
    _out_scale(rp, LINEAR * rp.out_gain)                # see LINEAR
    w = window(*compose(rp.prep_amps, tpl_out(rp)))
    k, leak = rp.r("PRE_K1"), rp.r("PRE_LEAK")
    # The leak, acc >> leak, rounds down, so with a zero-mean window the integrator has no single steady state: it
    # drifts (over ms) to anywhere in [0, 2^leak), a DC term of up to k 2^leak / 2^24 DAC codes that depends on the
    # history (harmless behind the AC-coupled modulators). The check is differential, so that the measured response's
    # own error on this window (~4 %) cancels: IN1 with the pre-emphasis on minus IN1 with it off must be
    # beta (w_pre - w) + DC through the measured response, with beta = 1 (a wrong sign or scale of k: -1, 2, ...).
    time.sleep(20e-3)
    w_pre = preemph(w, k, leak)
    raw_on = rp.capture_raw(16)
    rp._ctrl(pre1=False)
    time.sleep(2e-3)
    raw_off = rp.capture_raw(16)
    DATA["raw_preemphasis_on"], DATA["raw_preemphasis_off"], DATA["w_preemphasis"] = raw_on, raw_off, w_pre
    dlt = raw_on.astype(float).mean(0) - raw_off.astype(float).mean(0)
    pd = ch.predict(w_pre - w, off) - ch.base
    A = np.stack([np.ones(FRAME), pd], 1)
    (c, beta), *_ = np.linalg.lstsq(A, dlt, rcond=None)
    res = float(np.sqrt(((dlt - A @ [c, beta]) ** 2).mean()) / np.sqrt(((beta * (pd - pd.mean())) ** 2).mean()))
    info(f"pre-emphasis (tau {tau * 1e6:g} us: k {k}, leak {leak}) on OUT1, step window (10 bins +, 10 -) at "
         f"{rp.out_gain:.3g} of full scale: IN1 (on - off) = {beta:.3f} x the predicted pre-emphasis + "
         f"{c / ch.gain:+.0f} DAC codes of DC; residual {100 * res:.1f} % of the pre-emphasis signal")
    check(abs(beta - 1) < 0.1, "pre-emphasis: IN1 changes by the predicted pre-emphasis (beta within 10 % of 1)")
    rp.set_dc_balance(1, n_comp=4, preemphasis_tau=None)


def _tag_burst(rp, seconds, **kw):
    """Tags of a burst of about `seconds` with the tagger on, and the number lost (0 unless the ring overflowed)."""
    rp.set_tagger(enable=False, **kw)
    rp.tagger_enable(True)
    time.sleep(seconds)
    rp.tagger_enable(False)
    n = rp.tag_count()
    tags, lost = rp.read_tags()
    return tags, lost, n


def test_tagger(rp):
    section("click tagger on IN2 (OUT2 -> IN2 as the click signal)")
    restore(rp)
    # one pulse per frame: bypass mode (y = a), a single-bin preparation
    rp.mode("bypass")
    rp.prepare(np.eye(NBINS)[3])
    time.sleep(2e-3)
    raw = rp.capture_raw(16, ch=2)
    base = float(np.median(raw))
    peak = float(raw.astype(float).mean(0).max())
    level = (peak - base) / 2
    thr, rearm = int(round(base + level)), int(round(base + level / 2))
    emu = h33_tags.emulate(raw.ravel(), thr, rearm)
    s_emu = sorted({e[0] % FRAME for e in emu})
    info(f"one pulse per frame on OUT2 (bin 3): IN2 baseline {base:.0f}, peak {peak:.0f} codes; threshold {thr}, "
         f"re-arm {rearm}; a raw capture of 16 frames crosses it at frame sample(s) {s_emu}, {len(emu)} times")
    tags, lost, n = _tag_burst(rp, 2e-3, level=level, baseline=base)
    DATA["tags_single"] = tags
    fr = h33_tags.unwrap_frames(tags["frame"])
    ok = (len(tags) > 500 and lost == 0 and n == len(tags) and len(s_emu) == 1
          and np.all(tags["sample"] == s_emu[0]) and np.all(np.diff(fr) == 1))
    check(ok, f"{len(tags)} tags (TAG_CNT {n}, {lost} lost): one per frame in consecutive frames, all at frame sample "
          f"{sorted(set(tags['sample'].tolist()))} as in the raw capture")
    check(bool(np.all(tags["xa"] < thr) and np.all(tags["xb"] >= thr)),
          f"every tag's samples straddle the threshold: xa {tags['xa'].min()}..{tags['xa'].max()} < {thr} <= xb "
          f"{tags['xb'].min()}..{tags['xb'].max()}")
    tc = h33_tags.crossing_time(tags, thr)
    info(f"interpolated crossing time: frame sample {tc.mean():.3f}, RMS {8 * tc.std():.2f} ns (sample grid 8 ns)")
    # words 1-3: the six samples xp xa [xb] xc xd xe of every tag are the raw capture's samples around the crossing
    # (the pulse is the same in every frame, so they agree within the ADC noise)
    if len(s_emu) == 1 and len(tags):
        mean = raw.astype(float).mean(0)
        dev = {k: float(np.abs(np.median(tags[k]) - mean[(s_emu[0] + h33_tags.SAMPLE_POS[k]) % FRAME]))
               for k in h33_tags.SAMPLE_POS}
        spread = max(float(tags[k].astype(float).std()) for k in h33_tags.SAMPLE_POS)
        tol = max(8.0, 0.03 * (peak - base))
        DATA["tag_samples_dev"] = np.array(list(dev.values()))
        check(max(dev.values()) < tol and spread < tol,
              "tag words 1-3: xp, xa, xb, xc, xd, xe equal the raw capture at frame samples s-2 .. s+3 (median "
              "deviation " + ", ".join(f"{k} {v:.1f}" for k, v in dev.items()) + f" codes; spread {spread:.1f}; "
              f"tolerance {tol:.0f})")
        tf, amp, res = h33_tags.fit_time(tags, template=(8.0 * np.arange(-3, 8), np.r_[0.0, mean[
            [(s_emu[0] + k) % FRAME for k in range(-2, 8)]] - base]))
        info(f"template fit with the raw capture's own pulse as the template (8 ns grid): frame sample "
             f"{np.nanmean(tf):.3f}, RMS {8 * np.nanstd(tf):.3f} ns, amplitude {np.nanmedian(amp):.0f} codes "
             f"(a loopback pulse comes at the same phase every frame, so this is the noise only)")
    # the ring read as one block equals word-by-word reads (the tagger is off, the ring is static)
    blk = rp.io.read_block(drv.TAGS, 256)
    one = np.array([rp.io.read32(drv.TAGS + 4 * i) for i in range(256)], dtype=np.uint32)
    check(np.array_equal(blk, one), "block read of the tag ring equals word-by-word reads (256 words)")
    # delay calibration as the experiment will do it: the most frequent frame sample of a single-bin pulse
    rp.set_tagger(level=level, baseline=base)
    d, hist = rp.measure_tag_delay(0.02)
    rp.tagger_enable(False)
    start2 = (d - 15) % FRAME
    DATA["tag_delay_hist"], DATA["tag_start"] = hist, start2
    check(d == s_emu[0] and hist[d] == hist.sum(), f"measure_tag_delay: bin 3 clicks at frame sample {d}, so bin 0 "
          f"starts at frame sample {start2} (out2_off {rp.timing['out2_off']} + 25 + cable and converters)")
    # hold-off longer than a frame: every second pulse
    tags, lost, n = _tag_burst(rp, 2e-3, level=level, baseline=base, holdoff=200)
    fr = h33_tags.unwrap_frames(tags["frame"])
    check(len(tags) > 250 and lost == 0 and np.all(np.diff(fr) == 2),
          f"hold-off 200 samples: a click in every second frame ({len(tags)} tags, frame steps "
          f"{sorted(set(np.diff(fr).tolist()))})")
    # throughput of the readout on the board: 1 click per frame = 1e6 per second
    rp.set_tagger(level=level, baseline=base)
    t0, got, lost_all = time.time(), 0, 0
    while time.time() - t0 < 0.5:
        w, l = rp.read_tag_words()
        got += len(w) // drv.TAG_WORDS; lost_all += l
    dt = time.time() - t0
    rp.tagger_enable(False)
    DATA["tag_throughput"] = np.array([got / dt, lost_all / dt])
    info(f"readout on the board at 1e6 clicks per second: {got / dt:.3g} tags per second read, {lost_all / dt:.3g} "
         f"lost (ring of {drv.NTAGS}, {4 * drv.TAG_WORDS} bytes per tag)")
    # the whole ring after that run (half a million clicks, one per frame): read in slot order from the oldest, its
    # 8192 tags are consecutive frames, across 0x80000 (slots 4095 | 4096, the ring's second address region) too
    n, s0 = rp.tag_count(), (s_emu[0] if s_emu else -1)
    ring = h33_tags.decode(rp.io.read_block(drv.TAGS, drv.TAG_WORDS * drv.NTAGS))[0]
    seq = np.roll(ring, -(n % drv.NTAGS))
    steps = np.diff(h33_tags.unwrap_frames(seq["frame"]))
    one = np.array([rp.io.read32(drv.TAGS + 16 * 4095 + 4 * i) for i in range(2 * drv.TAG_WORDS)], dtype=np.uint32)
    check(n > drv.NTAGS and np.all(steps == 1) and np.all(seq["sample"] == s0)
          and np.array_equal(one, h33_tags.encode(ring[4095:4097])),
          f"whole ring after {n} tags: {drv.NTAGS} consecutive frames in slot order, all at frame sample {s0} "
          f"(frame steps {sorted(set(steps.tolist()))}); slots 4095 and 4096 read word by word equal the block read")
    # psi in context B: several pulses per frame, both signs
    restore(rp)
    _out_scale(rp, LINEAR)
    rp.interferometer("B"); rp.prepare("psi")
    time.sleep(2e-3)
    raw = rp.capture_raw(16, ch=2)
    m = raw.astype(float).mean(0)
    base = float(np.median(raw))
    for neg in (False, True):
        # threshold and re-arm level with the widest clearance from every sample of the mean frame: a sample near
        # one of them would click, or re-arm, in some frames only (noise), and the comparison needs certainty
        mp = (base - m) if neg else (m - base)                    # pulses positive-going, baseline 0
        peak = mp.max()
        level, rlevel, clear = max(((lv, rl, min(np.abs(mp - lv).min(), np.abs(mp - rl).min()))
                                    for lv in np.linspace(0.3, 0.8, 26) * peak
                                    for rl in np.linspace(0.1, 0.6, 26) * peak if rl < lv - 0.1 * peak),
                                   key=lambda t: t[2])
        b = -base if neg else base
        thr, rearm = int(round(b + level)), int(round(b + rlevel))
        per = [sorted(e[0] % FRAME for e in h33_tags.emulate(raw[f0:f0 + 3].ravel(), thr, rearm, negative=neg)
                      if FRAME <= e[0] < 2 * FRAME) for f0 in range(0, 14)]
        want = per[0]
        tags, lost, n = _tag_burst(rp, 3e-4, level=level, rearm_level=rlevel, baseline=base, negative=neg)
        fr = h33_tags.unwrap_frames(tags["frame"])
        full = (fr > fr[0]) & (fr < fr[-1])                       # the first and last frames are partial
        nfr = int(fr[-1] - fr[0]) - 1
        hist = h33_tags.sample_histogram(tags[full])
        ok = (all(p == want for p in per) and len(want) >= 3 and lost == 0 and nfr > 50
              and sorted(np.nonzero(hist)[0].tolist()) == want and np.all(hist[want] == nfr))
        check(ok, f"psi in context B, {'negative' if neg else 'positive'} pulses, threshold {thr}, re-arm {rearm} "
              f"({clear:.0f} codes clear of every sample): {len(want)} clicks in each of {nfr} frames, at frame "
              f"samples {want} as in the raw capture" + ("" if ok else
              f"; got {dict((int(i), int(hist[i])) for i in np.nonzero(hist)[0])}"))
        DATA[f"tags_psi_{'neg' if neg else 'pos'}"] = tags
    _out_scale(rp, 1.0)
    rp.w("TAG_CTRL", 0)
    restore(rp)


def test_counters(rp):
    section("counters")
    st = rp.status()
    info(f"status {st}")
    check(st["clip1"] == 0 and st["clip2"] == 0, f"no clipped samples (OUT1 {st['clip1']}, OUT2 {st['clip2']})")
    check(st["late1"] == 0 and st["late2"] == 0, f"no late (dark) windows since the counters were cleared "
          f"(OUT1 {st['late1']}, OUT2 {st['late2']})")


def main(argv=None, backend=None):
    global LINEAR
    ap = argparse.ArgumentParser()
    ap.add_argument("--realization", default="H33_alt_balanced.npz")
    ap.add_argument("--out", default="hwtest.npz")
    ap.add_argument("--linear", type=float, default=LINEAR,
                    help="output scale of the psi, triangle and pre-emphasis waveform checks (see LINEAR)")
    args = ap.parse_args(argv)
    LINEAR = args.linear
    rp = H33Pitaya(backend)          # backend: None = /dev/mem; anything with read32/write32 for a dry run
    test_identity(rp)
    test_frames(rp)
    setup(rp, args.realization)
    test_in_offset(rp)
    ch1 = test_out1(rp)
    errs = test_compute(rp)
    d = test_in_delay_scan(rp, DATA["in_delay_measured"])
    rp.clear_counters()
    test_bypass(rp)
    test_out2(rp)
    rp.clear_counters()
    time.sleep(0.05)
    test_counters(rp)
    test_triangle(rp, ch1)
    test_linearity(rp, ch1)
    test_corrections(rp, ch1)
    test_tagger(rp)
    rp.stop()
    np.savez(args.out, **{k: np.asarray(v) for k, v in DATA.items()})
    bad = [m for ok, m in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks passed" + ("" if not bad else ":"))
    for m in bad:
        print("  FAIL  " + m)
    print(f"raw data in {args.out}; the system is left held (soft hold)")


if __name__ == "__main__":
    main()

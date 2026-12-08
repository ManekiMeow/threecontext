#!/usr/bin/env python3
"""Channel 1 with a 25 MHz subcarrier ("sideband detection"): a simulation against the present pulse scheme.

Channel 1 is OUT1 -> IM1 -> homodyne -> IN1. Two ways to carry the amplitude a_j of bin j (40 ns = 5 samples):

* pulse (present): IM1 at null, bin j = a_j x [1 1 1 1 0], compensation pulse in the empty bins, LO locked to the
  signal quadrature, IN1 bin = matched 5-tap sum. "pulse0" is the same with the 5 input taps made zero-mean.
* side: IM1 biased off null by `bias` (field units, u = 0 is null), bin j = a_j x one 25 MHz cycle sin(2 pi k/5),
  LO locked to the carrier at the top of the fringe, IN1 bin = 5-tap matched filter made zero-mean, so the carrier
  (DC) and anything slow are rejected. Each bin has zero area, so no compensation is needed.

Both run on the present FPGA image: templates are signed Q1.15 registers (TPL_OUT, TPL_IN) and the arcsin table
acts sample by sample.

Model (one frame of 1 us is periodic, so every filter is applied exactly as a steady state by FFT, 1 GS/s):
  DAC (14 bit, ZOH) -> 2nd-order low pass `fc_drive` -> AC coupling of IM1 (50 kHz) -> u = bias + u_fs * V
  IM1 field  E = ((1+d) e^{i(1+c)u} - (1-d) e^{-i(1-c)u}) / 2,   d = 10^(-ER/20) (ER = 1/d^2), c = chirp
  homodyne   h = Re(e^{-i phi} E) -> 2nd-order low pass `fc_det` -> ADC (125 MS/s) -> 5-tap bins
Calibration as on the bench: a zero frame (offset), one small single-bin frame (input taps and in_delay), and 20
small single-bin frames (20x20 crosstalk matrix C, removed by solving C a = a_raw). Then the bias or the LO phase
is moved ("drift after calibration") and the 61 test vectors (psi' and the 60 basis vectors of
H33_alt_balanced.npz, each at full scale) are measured. Figures:
  leak  the largest probability measured on an event whose ideal probability is 0 (the analogue of 1/ER)
  dp    the largest |p - p_th| over the 3 contexts and 61 preparations
Noise is not simulated: "SNR" is the white-noise penalty of the scheme relative to the pulse scheme, per bin.

Run: python3 H33/sideband_sim.py   (writes nothing; the log of the run is sideband_sim.log)
"""
import os
import numpy as np

OS = 8                      # fine points per 8 ns sample
NS, NB, W = 125, 20, 5      # samples per frame, bins, samples per bin
N = NS * OS
F = np.fft.rfftfreq(N, 1 / (125e6 * OS))
DATA0 = 25                  # first data sample of the OUT1 window (compensation at 0..19, guard 20..24)
HERE = os.path.dirname(os.path.abspath(__file__))

NOM = dict(scheme="pulse", bias=0.0, er_db=30.0, chirp=0.0, u_fs=np.pi * 0.5 / 6, fc_drive=60e6, fc_det=60e6,
           ac_im=50e3, ac_det=None, lut=True, adc_phase=0, dtheta=0.0, dphi=0.0, tpl=None)
TPL = {"pulse": np.array([1, 1, 1, 1, 0.0]), "pulse0": np.array([1, 1, 1, 1, 0.0]),
       "side": np.sin(2 * np.pi * np.arange(5) / 5), "side_h": np.sin(2 * np.pi * (np.arange(5) + 0.5) / 5)}


def lp2(fc):
    if fc is None:
        return np.ones(F.size, complex)
    s = 1j * F / fc
    return 1 / (1 + np.sqrt(2) * s + s * s)


def hp1(fc):
    if fc is None:
        return np.ones(F.size, complex)
    s = 1j * F / fc
    return s / (1 + s)


def filt(x, H):
    return np.fft.irfft(np.fft.rfft(x) * H, N)


def field(u, p):
    d, c = 10 ** (-p["er_db"] / 20), p["chirp"]
    return 0.5 * ((1 + d) * np.exp(1j * (1 + c) * u) - (1 - d) * np.exp(-1j * (1 - c) * u))


def lock_phase(p, bias):
    """LO phase the servo holds: the signal quadrature (pulse, IM at null) or the carrier (side, top of fringe)."""
    if p["scheme"].startswith("pulse"):
        return np.angle(field(bias + 1e-6, p) - field(bias - 1e-6, p))
    return np.angle(field(bias, p))


def dac_frame(amps, p):
    """One 125-sample OUT1 frame as the FPGA composes it, in units of DAC full scale."""
    tpl = TPL[p["scheme"]] if p["tpl"] is None else p["tpl"]
    x = np.clip(amps[:, None] * tpl[None, :], -1, 1)
    u = np.arcsin(x * np.sin(p["u_fs"])) / p["u_fs"] if p["lut"] else x
    v = np.round(u * 8191) / 8191
    fr = np.zeros(NS)
    fr[:20] = np.clip(-v.sum() / 20, -1, 1)          # compensation, n_comp = 4 (zero for a zero-area template)
    fr[DATA0:] = v.ravel()
    return fr


def adc(amps, p):
    V = filt(np.repeat(dac_frame(amps, p), OS), lp2(p["fc_drive"]) * hp1(p["ac_im"]))
    bias = p["bias"] + p["dtheta"]
    u = bias + p["u_fs"] * V
    phi = (lock_phase(p, bias) if p["scheme"].startswith("side") else lock_phase(p, p["bias"])) + p["dphi"]
    h = np.real(np.exp(-1j * phi) * field(u, p))
    h = filt(h, lp2(p["fc_det"]) * hp1(p["ac_det"]))
    return h[p["adc_phase"]::OS][:NS]


def bins(x, d, w):
    idx = (d + W * np.arange(NB)[:, None] + np.arange(W)[None, :]) % NS
    return x[idx] @ w


def calibrate(p, eps=0.05):
    x0 = adc(np.zeros(NB), p)
    e = np.zeros(NB)
    e[10] = eps
    r = adc(e, p) - x0
    d = max(range(DATA0, DATA0 + 15), key=lambda d: np.sum(r[(d + 50 + np.arange(W)) % NS] ** 2))
    w = r[(d + 50 + np.arange(W)) % NS].copy()
    if p["scheme"] != "pulse":
        w -= w.mean()                                   # zero-mean input taps: DC and slow drifts are rejected
    w /= np.linalg.norm(w)
    a0 = bins(x0, d, w)
    C = np.empty((NB, NB))
    for i in range(NB):
        e = np.zeros(NB)
        e[i] = eps
        C[:, i] = (bins(adc(e, p), d, w) - a0) / eps
    return dict(d=d, w=w, a0=a0, C=C)


def measure(v, p, cal):
    amps = v / np.max(np.abs(v))
    return np.linalg.solve(cal["C"], bins(adc(amps, p), cal["d"], cal["w"]) - cal["a0"])


def load_vectors():
    z = np.load(os.path.join(HERE, "H33_alt_balanced.npz"))
    B = z["bases"]
    return B, [z["state"]] + [B[k, j] for k in range(3) for j in range(NB)]


def score(p_cal, p_meas, B, vecs):
    cal = calibrate(p_cal)
    leak, dp = 0.0, 0.0
    for v in vecs:
        a = measure(v, p_meas, cal)
        for l in range(3):
            pm, pt = (B[l] @ a) ** 2 / (a @ a), (B[l] @ v) ** 2 / (v @ v)
            dp = max(dp, np.max(np.abs(pm - pt)))
            if np.any(pt < 1e-12):
                leak = max(leak, np.max(pm[pt < 1e-12]))
    Ci = np.linalg.inv(cal["C"])
    noise = np.sqrt(np.mean(np.sum(Ci ** 2, axis=1)))   # per bin, for unit white noise per ADC sample, FS units
    return leak, dp, noise


def scheme_defaults(s):
    return dict(NOM, scheme=s, bias=0.0 if s.startswith("pulse") else 0.3)


def table(title, rows, B, vecs, ref_noise):
    print(f"\n{title}")
    print(f"  {'case':<56} {'leak':>9} {'dp':>9} {'SNR':>7}")
    for name, pc, pm in rows:
        leak, dp, noise = score(pc, pm, B, vecs)
        print(f"  {name:<56} {leak:9.2e} {dp:9.2e} {20 * np.log10(ref_noise / noise):+6.1f}dB")


def linearity(p):
    """Single bin 10 at 21 levels -FS..FS (bins solved with C): worst deviation from the small-signal line."""
    cal = calibrate(p)
    lv = np.linspace(-1, 1, 21)
    out = []
    for a in lv:
        e = np.zeros(NB)
        e[10] = a
        out.append(np.linalg.solve(cal["C"], bins(adc(e, p), cal["d"], cal["w"]) - cal["a0"])[10])
    out = np.array(out)
    return np.max(np.abs(out - lv)) * 100


def main():
    B, vecs = load_vectors()
    pulse, pulse0, side = (scheme_defaults(s) for s in ("pulse", "pulse0", "side"))
    _, _, ref_noise = score(pulse, pulse, B, vecs)

    print("Channel 1 sideband detection: leak = largest probability on an ideally dark event, dp = largest |p - p_th|")
    print("over psi' and the 60 basis vectors in all 3 contexts; SNR = white-noise penalty against the pulse scheme.")
    print(f"Nominal: ER {NOM['er_db']:.0f} dB, full scale u = {NOM['u_fs']:.3f} rad (0.5 V into 50 Ohm, V_pi 3 V), "
          f"arcsin table on, drive and detector 2nd-order {NOM['fc_drive'] / 1e6:.0f} MHz, IM1 AC-coupled "
          f"{NOM['ac_im'] / 1e3:.0f} kHz; side bias {side['bias']} rad")

    print("\nLinearity, single bin from -FS to +FS (worst deviation from the line, % of FS):")
    for name, p in (("pulse", pulse), ("side", side)):
        print(f"  {name:<6} table on {linearity(p):5.2f} %   table off {linearity(dict(p, lut=False)):5.2f} %")

    rows = []
    for name, p in (("pulse", pulse), ("pulse0", pulse0), ("side", side)):
        rows.append((f"{name}: as calibrated", p, p))
    table("1. As calibrated (crosstalk, nonlinearity, AC coupling only)", rows, B, vecs, ref_noise)

    rows = []
    for dt in (0.003, 0.01, 0.03):
        for name, p in (("pulse", pulse), ("pulse0", pulse0), ("side", side)):
            rows.append((f"{name}: bias moves {dt} rad after calibration", p, dict(p, dtheta=dt)))
    table("2. IM1 bias drift after calibration (0.01 rad = 0.6 % of V_pi)", rows, B, vecs, ref_noise)

    rows = []
    for dphi in (0.05, 0.1, 0.2):
        for name, p in (("pulse", pulse), ("pulse0", pulse0), ("side", side)):
            rows.append((f"{name}: LO phase off by {dphi} rad", p, dict(p, dphi=dphi)))
    table("3. LO phase error after calibration", rows, B, vecs, ref_noise)

    rows = []
    for er in (15, 20, 30, 40):
        for name, p in (("pulse", pulse), ("side", side)):
            q = dict(p, er_db=er)
            rows.append((f"{name}: ER {er} dB, LO phase off by 0.05 rad", q, dict(q, dphi=0.05)))
    table("4. Extinction ratio (LO phase 0.05 rad off after calibration)", rows, B, vecs, ref_noise)

    rows = []
    for b in (0.1, 0.2, 0.3, 0.5, np.pi / 4):
        for er in (20, 30):
            q = dict(side, bias=b, er_db=er)
            rows.append((f"side: bias {b:.2f} rad, ER {er} dB, then +0.01, LO +0.05 rad", q, dict(q, dtheta=0.01, dphi=0.05)))
    table("5. Side scheme: choice of bias (carrier for the LO lock against signal)", rows, B, vecs, ref_noise)

    print("\n   bias  carrier intensity  carrier/sideband phase (ER 20, 30 dB)  homodyne DC / FS signal")
    for b in (0.1, 0.2, 0.3, 0.5, np.pi / 4):
        ph = []
        for er in (20, 30):
            q = dict(side, er_db=er)
            car = field(b, q)
            sb = field(b + 1e-6, q) - field(b - 1e-6, q)
            ph.append(np.angle(sb / car))
        print(f"   {b:4.2f}  {np.sin(b) ** 2 * 100:6.1f} % of peak     {ph[0]:+.3f}, {ph[1]:+.3f} rad"
              f"                    {np.sin(b) / (np.cos(b) * side['u_fs']):5.2f}")

    rows = []
    for fc in (40e6, 60e6, 100e6):
        for name, p in (("pulse", pulse), ("side", side), ("side, half-sample phase", dict(side, scheme="side_h"))):
            q = dict(p, fc_drive=fc, fc_det=fc)
            rows.append((f"{name}: bandwidth {fc / 1e6:.0f} MHz", q, q))
    table("6. Analog bandwidth (drive and detector, each 2nd order)", rows, B, vecs, ref_noise)

    rows = []
    for c in (0.0, 0.1, 0.5):
        for name, p in (("pulse", pulse), ("side", side)):
            q = dict(p, chirp=c)
            rows.append((f"{name}: chirp {c}, bias +0.01, LO +0.05 rad", q, dict(q, dtheta=0.01, dphi=0.05)))
    table("7. Modulator chirp (common-mode phase)", rows, B, vecs, ref_noise)


if __name__ == "__main__":
    main()

"""Host-side test of the click tags (sw/h33_tags.py), no FPGA and no simulator needed: numpy only.

1. Timing with synthetic pulses. A train of stretched SNSPD pulses (the default template, h33_template_x1.csv:
   the peak-hold board's one-photon pulse after the Red Pitaya's front end) on a 0.24 V baseline, with 0.6 mV RMS
   white noise, sampled every 8 ns at a random phase, in ADC codes (8192 per volt, LV range), rounded. emulate()
   makes the tagger's decisions as the FPGA does; the tags go through encode/decode (the FPGA's 4-word format).
   Then the arrival time of every pulse is estimated with crossing_time (linear between xa and xb) and with
   fit_time (template fit to xa..xd, baseline from the median of xp), and compared with the truth:
     a) every pulse one photon (the template exactly): the fit is limited by the noise only;
     b) pulse heights spread by 18 % RMS (the spread of H33/peakdet/sim/mc.py), the template scaled: the fixed
        threshold walks, the fit with its free amplitude does not.
   The peak-hold board's own Monte Carlo (H33/peakdet/sim/rpfit.py: amplitude-dependent pulse shape, board noise)
   gave 0.48 ns for the fit and 1.6 ns for the interpolation; this test has no shape change, so its fit is better.
2. Formats: tags of the 2-word format (before FPGA ID 0x48330004) still decode, crossing_time works on them (and on
   an old saved array without the new fields), and fit_time refuses them with a clear message; the template can be
   given as arrays or a CSV path.
3. Stream: the Receiver reads a 4-word stream and an old 2-word one (from a local TCP server thread, data split at
   odd places), markers included.
Usage: python3 H33/fpga/sim/test_tag_fit.py     (exits non-zero on any failure)
"""
import json, os, socket, sys, tempfile, threading, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "sw"))
import h33_tags as T

CODES_PER_V = 8192.0          # LV input: +-1 V over 14 bits
BASE_V, NOISE_V = 0.24, 0.6e-3
THR_V, REARM_V = 0.040, 0.020  # above the baseline
FAILS = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        FAILS.append(msg)


def pulse_train(n, rng, amp_spread=0.0, spacing_ns=400.0):
    """IN2 samples (codes) of n pulses, their true times (in samples) and heights."""
    tt, v = T.load_template()
    t0 = spacing_ns * (np.arange(n) + 0.5) + rng.uniform(0, 8, n) + rng.uniform(-50, 50, n)
    amp = np.clip(rng.normal(1.0, amp_spread, n), 0.55, None) if amp_spread else np.ones(n)
    ts = T.SAMPLE_NS * np.arange(int(spacing_ns * (n + 1) / T.SAMPLE_NS))
    x = np.full(ts.size, BASE_V)
    for a, t in zip(amp, t0):                     # each pulse touches only its own stretch of samples
        k0, k1 = np.searchsorted(ts, [t + tt[0], t + tt[-1]])
        x[k0:k1] += a * np.interp(ts[k0:k1] - t, tt, v, left=0.0, right=0.0)
    x += rng.normal(0, NOISE_V, x.size)
    return np.round(x * CODES_PER_V).astype(np.int64), t0 / T.SAMPLE_NS, amp


def tags_of(x, thr, rearm):
    """emulate()'s tags as the FPGA writes them (frame, sample, samples), through encode and decode."""
    em = T.emulate(x, thr, rearm)
    t = np.zeros(len(em), T.TAG_DTYPE)
    i = np.array([e[0] for e in em])
    t["frame"], t["sample"] = i // T.FRAME, i % T.FRAME
    for j, k in enumerate(("xa", "xb", "xc", "xd", "xp", "xe")):
        t[k] = [e[1 + j] for e in em]
    back, lost = T.decode(T.encode(t))
    assert lost == 0 and np.array_equal(back, t), "encode/decode round trip"
    return back


def timing_case(label, amp_spread, n=3000, seed=1):
    rng = np.random.default_rng(seed)
    x, t_true, amp = pulse_train(n, rng, amp_spread)
    base = BASE_V * CODES_PER_V
    thr, rearm = int(round(base + THR_V * CODES_PER_V)), int(round(base + REARM_V * CODES_PER_V))
    tags = tags_of(x, thr, rearm)
    print(f"\n[{label}: {n} pulses, noise {NOISE_V * 1e3:.1f} mV = {NOISE_V * CODES_PER_V:.1f} codes, "
          f"threshold {THR_V * 1e3:.0f} mV, peak {T.load_template()[1].max() * 1e3:.0f} mV]")
    check(len(tags) == n, f"one tag per pulse ({len(tags)} tags for {n} pulses)")
    if len(tags) != n:
        return None
    frame0 = tags["frame"].astype(np.int64) * T.FRAME
    # linear interpolation between xa and xb: its constant offset (threshold crossing vs arrival) is removed
    e_lin = (frame0 + T.crossing_time(tags, thr) - t_true) * T.SAMPLE_NS
    t0 = time.time()
    tf, a_fit, res = T.fit_time(tags)
    dt = time.time() - t0
    e_fit = (frame0 + tf - t_true) * T.SAMPLE_NS
    r_lin, r_fit = e_lin.std(), np.nanstd(e_fit)
    print(f"  info  linear xa-xb: RMS {r_lin:.3f} ns (offset {e_lin.mean():+.2f} ns); template fit xa..xd: RMS "
          f"{r_fit:.3f} ns (offset {np.nanmean(e_fit):+.3f} ns), worst {np.nanmax(np.abs(e_fit)):.2f} ns; "
          f"fit residual {np.nanmedian(res):.1f} codes (median); {len(tags) / dt:.0f} tags per second")
    check(np.isfinite(tf).all(), "the fit converges for every tag")
    check(r_fit < 0.5 and r_fit < r_lin / 3, f"the fit times the pulses to {r_fit:.3f} ns RMS (< 0.5 ns, and better "
          f"than 1/3 of the linear interpolation's {r_lin:.3f} ns)")
    check(abs(np.nanmean(e_fit)) < 0.1, f"the fit has no offset: {np.nanmean(e_fit):+.3f} ns (the template's t = 0 "
          "is the pulse's time)")
    h = a_fit / (amp * T.load_template()[1].max() * CODES_PER_V)
    check(abs(np.median(h) - 1) < 0.01 and h.std() < 0.02, f"fitted amplitude / true height: median "
          f"{np.median(h):.4f}, spread {h.std():.4f}")
    # more samples: xp..xe
    tf6, _, _ = T.fit_time(tags, samples=("xp", "xa", "xb", "xc", "xd", "xe"))
    print(f"  info  fit to xp..xe (6 samples): RMS {np.std((frame0 + tf6 - t_true) * T.SAMPLE_NS):.3f} ns")
    return tags, thr


def format_tests(tags, thr):
    print("\n[formats]")
    # the 2-word format: words 0 and 1 of each tag
    w2 = T.encode(tags).reshape(-1, 4)[:, :2].ravel()
    old, lost = T.decode(w2, words_per_tag=2)
    same = all(np.array_equal(old[k], tags[k]) for k in ("frame", "sample", "xa", "xb"))
    check(same and lost == 0 and np.all(old["xc"] == T.NO_SAMPLE),
          f"2-word tags (before ID 0x48330004) decode: frame, sample, xa, xb as recorded, xc..xe = NO_SAMPLE")
    check(np.allclose(T.crossing_time(old, thr), T.crossing_time(tags, thr)), "crossing_time works on 2-word tags")
    # an array saved by the old receive (np.savez of the old dtype)
    old_dtype = np.dtype([("frame", "<u4"), ("sample", "u1"), ("xa", "<i2"), ("xb", "<i2")])
    a = np.zeros(len(tags), old_dtype)
    for k in old_dtype.names:
        a[k] = tags[k]
    f = os.path.join(tempfile.mkdtemp(), "old.npz")
    np.savez(f, tags=a, lost=0, settings=json.dumps({"threshold": thr}))
    a = np.load(f)["tags"]
    check(np.allclose(T.crossing_time(a, thr), T.crossing_time(tags, thr)), "an old saved tags array (np.load) "
          "works with crossing_time")
    for arr, what in ((old, "2-word tags"), (a, "the old saved array")):
        try:
            T.fit_time(arr, baseline=0)
            check(False, f"fit_time refuses {what}")
        except ValueError as e:
            check("0x48330004" in str(e), f"fit_time refuses {what}: {e}")
    # the template as a parameter: arrays, a CSV path, a different column
    tt, v = T.load_template()
    ref = T.fit_time(tags[:300])[0]
    check(np.allclose(T.fit_time(tags[:300], template=(tt, 3 * v))[0], ref, atol=1e-9)
          and np.allclose(T.fit_time(tags[:300], template=T.TEMPLATE)[0], ref, atol=1e-9),
          "the template as (t_ns, v) arrays (any scale) or as a CSV path gives the same times")
    wrong = T.fit_time(tags[:300], template=T.load_template(column="v_board_V"))[0]
    check(not np.allclose(wrong, ref, atol=0.01), f"another template gives other times (board output without the "
          f"front end: mean shift {8 * np.mean(wrong - ref):+.2f} ns)")


def _serve(chunks, port_box, ready):
    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    srv.bind(("127.0.0.1", 0))
    srv.listen(1)
    port_box.append(srv.getsockname()[1])
    ready.set()
    conn, _ = srv.accept()
    for c in chunks:
        conn.sendall(c)
        time.sleep(0.01)
    time.sleep(0.3)
    conn.close()
    srv.close()


def stream_tests(tags):
    print("\n[stream: Receiver over a local TCP connection]")
    t = tags[:5]
    for words, header, label in (
            (T.encode(t), {"threshold": 1, "words_per_tag": 4}, "4-word stream"),
            (T.encode(t).reshape(-1, 4)[:, :2].ravel(), {"threshold": 1, "id": 0x48330003}, "old 2-word stream")):
        n = 2 if "id" in header else 4
        rec = words.reshape(-1, n)
        marker = np.array([T.MARKER, 7] + [0] * (n - 2), "<u4")
        keep = np.array([T.MARKER, 0] + [0] * (n - 2), "<u4")
        body = np.concatenate([rec[:2].ravel(), marker, rec[2:].ravel(), keep]).astype("<u4").tobytes()
        data = (json.dumps(header) + "\n").encode() + body
        cuts = [0, 5, len(data) // 2 + 3, len(data) - 6, len(data)]          # split anywhere, even in a record
        port, ready = [], threading.Event()
        th = threading.Thread(target=_serve, args=([data[a:b] for a, b in zip(cuts, cuts[1:])], port, ready),
                              daemon=True)
        th.start()
        ready.wait(5)
        rx = T.Receiver("127.0.0.1", port[0])
        got, lost = rx.read(0.4)
        rx.close()
        same = len(got) == len(t) and all(np.array_equal(got[k], t[k]) for k in ("frame", "sample", "xa", "xb"))
        if n == 4:
            same = same and all(np.array_equal(got[k], t[k]) for k in ("xc", "xd", "xp", "xe"))
        check(same and lost == 7 and rx.words == n, f"{label}: {len(got)} tags as sent, {lost} reported lost "
              f"(marker), {rx.words} words per tag from the header")


def main():
    r = timing_case("a) one-photon pulses", 0.0)
    timing_case("b) pulse heights spread by 18 % RMS", 0.18, seed=2)
    if r is not None:
        format_tests(*r)
        stream_tests(r[0])
    print(f"\n{'ALL CHECKS PASSED' if not FAILS else f'{len(FAILS)} CHECK(S) FAILED'}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()

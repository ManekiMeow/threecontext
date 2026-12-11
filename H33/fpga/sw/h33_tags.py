"""Click tags of the H33 image (the IN2 tagger, rtl/h33_tag.v): decoding, a stream server for the Red Pitaya and a
receiver for a workstation. Needs numpy only (and h33_pitaya on the board).

The tagger is set up on the board first (H33Pitaya.set_tagger). Then, on the workstation, either

    python h33_tags.py receive --ssh root@rp-xxxxxx.local [--seconds 5] [--start S0] [--out tags.npz]

which starts the server on the board through ssh and reads its output (nothing but ssh needs to pass the network;
`ssh root@rp-xxxxxx.local` must work without a password prompt; copy h33_template_x1.csv along for fit_time), or,
with a TCP server started on the board,

    python3 h33_tags.py serve [--port 5533]                 (on the Red Pitaya, as root)
    python h33_tags.py receive rp-xxxxxx.local [--port 5533] ...

The stream is the same either way: one line of JSON (the tagger's settings, with "words_per_tag"), then 16-byte
records, four little-endian 32-bit words each, exactly as the FPGA stores them (FPGA ID 0x48330004 and later). The
samples are signed 14 bit, after the polarity flip; xb is the first sample at or above the threshold, and the others
are named by their place around it, 8 ns apart: xp xa [xb] xc xd xe.

    word 0: [6:0] frame sample (0..124) of xb, [31:7] frame number (low 25 bits of FRAME_CNT; a frame is 1 us, so
            it wraps every 33.5 s: unwrap_frames)
    word 1: [13:0] xa, the sample before xb, [29:16] xb
    word 2: [13:0] xc, the sample after xb, [29:16] xd, the sample after xc
    word 3: [13:0] xp, the sample before xa (the baseline in front of the pulse), [29:16] xe, the sample after xd

Before ID 0x48330004 a tag was words 0 and 1 only (8-byte records, and a header without "words_per_tag"); decode()
reads those with words_per_tag=2, and the Receiver does so by itself. Such tags carry NO_SAMPLE in xc, xd, xp, xe.

The server inserts a marker record when it could not keep up and tags were overwritten in the FPGA's ring of 8192:
word 0 = 0xFFFFFFFF (frame sample 127 never occurs), word 1 = the number of tags lost at that point (the other words
0). A marker with 0 lost is a keep-alive, sent every 0.5 s while there are no clicks.

Time of a click: the frame sample is on the FPGA's own 8 ns grid, the same index a raw capture of IN2 gives that
sample. For a finer estimate, crossing_time() interpolates the threshold crossing linearly between xa and xb, and
fit_time() fits a pulse template to xa, xb, xc, xd (amplitude and time free); for the stretched pulses of the
peak-hold board (H33/peakdet) the fit is far better (README, "Click tagger").
"""
import argparse, json, os, socket, subprocess, sys, threading, time
import numpy as np

NTAGS = 8192                     # tags in the FPGA's ring
TAG_WORDS = 4                    # 32-bit words per tag (2 before FPGA ID 0x48330004)
FRAME, NBINS = 125, 20
FRAME_WRAP = 1 << 25
SAMPLE_NS = 8.0
TAG_DTYPE = np.dtype([("frame", "<u4"), ("sample", "u1"), ("xa", "<i2"), ("xb", "<i2"), ("xc", "<i2"),
                      ("xd", "<i2"), ("xp", "<i2"), ("xe", "<i2")])
SAMPLE_POS = dict(xp=-2, xa=-1, xb=0, xc=1, xd=2, xe=3)    # place of each sample, in samples after xb
NO_SAMPLE = -32768               # a sample the tag does not hold (2-word tags: xc, xd, xp, xe)
MARKER = 0xFFFF_FFFF
PORT = 5533
TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "h33_template_x1.csv")


def _s14(v):
    v = (v & 0x3FFF).astype(np.int32)
    return np.where(v >= 8192, v - 16384, v).astype(np.int16)


def decode(words, words_per_tag=TAG_WORDS):
    """Tags from the stream's 32-bit words (words 0, 1, 2, 3 of the first tag, then the next tag's ...), and the
    number of tags the markers in them report lost. words_per_tag=2 reads the format before FPGA ID 0x48330004
    (words 0 and 1); its tags get NO_SAMPLE in xc, xd, xp, xe."""
    if words_per_tag not in (2, 4):
        raise ValueError(f"words_per_tag must be 2 or 4, not {words_per_tag}")
    w = np.asarray(words, dtype=np.uint32).reshape(-1, words_per_tag)
    mark = w[:, 0] == MARKER
    lost = int(w[mark, 1].sum())
    w = w[~mark]
    t = np.zeros(len(w), TAG_DTYPE)
    t["frame"] = w[:, 0] >> 7
    t["sample"] = w[:, 0] & 0x7F
    t["xa"] = _s14(w[:, 1])
    t["xb"] = _s14(w[:, 1] >> 16)
    if words_per_tag == 4:
        t["xc"], t["xd"] = _s14(w[:, 2]), _s14(w[:, 2] >> 16)
        t["xp"], t["xe"] = _s14(w[:, 3]), _s14(w[:, 3] >> 16)
    else:
        for k in ("xc", "xd", "xp", "xe"):
            t[k] = NO_SAMPLE
    return t, lost


def encode(tags):
    """The FPGA's words of the tags (the inverse of decode, 4 words per tag), e.g. to test a reader."""
    t = np.asarray(tags)
    f14 = lambda k: (t[k].astype(np.int64) & 0x3FFF).astype(np.uint32)
    w = np.zeros((len(t), 4), np.uint32)
    w[:, 0] = ((t["frame"].astype(np.uint32) & (FRAME_WRAP - 1)) << 7) | (t["sample"].astype(np.uint32) & 0x7F)
    w[:, 1] = f14("xa") | (f14("xb") << 16)
    w[:, 2] = f14("xc") | (f14("xd") << 16)
    w[:, 3] = f14("xp") | (f14("xe") << 16)
    return w.ravel()


def stream_words_per_tag(settings):
    """Words per tag of a stream, from its header (servers before FPGA ID 0x48330004 sent 2 and did not say so)."""
    return int(settings.get("words_per_tag", 2))


def unwrap_frames(frame, start=0):
    """Frame numbers as 64-bit integers that keep counting through the 25-bit wrap (tags are in time order)."""
    f = np.asarray(frame, dtype=np.int64)
    if len(f) == 0:
        return f
    d = np.diff(f, prepend=f[0])
    return f + FRAME_WRAP * np.cumsum(d < 0) + start


def crossing_time(tags, thr):
    """Frame sample of the threshold crossing, interpolated between the samples before and after it (in samples
    of 8 ns; the integer part is the tag's sample - 1). A click delayed by the hold-off (xa >= thr) gets its
    sample. Needs xa and xb only, so it works on tags of either format."""
    xa, xb = tags["xa"].astype(float), tags["xb"].astype(float)
    ok = (xa < thr) & (xb > xa)
    frac = np.where(ok, (xb - thr) / np.where(ok, xb - xa, 1.0), 0.0)
    return tags["sample"] - frac


# ---------------------------------------------------------------------------------- template fit
_TEMPLATES = {}


def load_template(path=None, column="v_rp_V"):
    """Pulse template (t_ns, v) from a CSV file: '#' comment lines, a header row naming the columns, one of them
    t_ns. Default: h33_template_x1.csv next to this file, the one-photon pulse of the peak-hold board (H33/peakdet)
    after the Red Pitaya's front end, column v_rp_V (volts, baseline removed; t_ns = 0 is the detector pulse)."""
    path = TEMPLATE if path is None else path
    key = (os.path.abspath(path), column)
    if key not in _TEMPLATES:
        with open(path) as f:
            lines = [ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")]
        names = [n.strip() for n in lines[0].split(",")]
        d = np.loadtxt(lines[1:], delimiter=",", ndmin=2)
        _TEMPLATES[key] = (d[:, names.index("t_ns")], d[:, names.index(column)])
    return _TEMPLATES[key]


def _template(template):
    """(t_ns, g) with g normalized to a peak of 1, from None (the default file), a CSV path or a (t_ns, v) pair."""
    if template is None or isinstance(template, str):
        t, v = load_template(template)
    else:
        t, v = (np.asarray(a, dtype=float) for a in template)
    if t.ndim != 1 or t.shape != v.shape or len(t) < 2 or np.any(np.diff(t) <= 0) or v.max() <= 0:
        raise ValueError("a template is (t_ns, v): increasing times, a positive peak")
    return t, v / v.max()


def fit_time(tags, baseline=None, template=None, samples=("xa", "xb", "xc", "xd"), span_ns=None, step_ns=0.01,
             chunk=16384):
    """Arrival time of each click from a least-squares fit of a pulse template to the tag's samples.

    The model of sample k (placed SAMPLE_POS[k] samples after xb, which is at frame sample s) is
        x_k = baseline + A g(8 ns (s + SAMPLE_POS[k] - t)),
    with the template g normalized to a peak of 1 and two free parameters per tag: the amplitude A (ADC codes) and
    the time t (frame samples, like crossing_time; t is when the template's t_ns = 0 falls, so with the default
    template it is the detector pulse's time plus the cable and converter delays, which are the same for every
    click). The fit scans t on a grid of step_ns (0.25 ns, then step_ns around the best point, then a parabola);
    t - s is searched over span_ns, by default from where g first reaches 1 % to 8 ns after its peak, which
    covers every threshold between 1 % and 100 % of the pulse height.

    tags      structured array from decode() (format with 4 words: xc and xd are needed)
    baseline  IN2 without a pulse, in codes after the polarity flip: a number or one per tag. None: the median of
              xp (the sample before xa) over all tags, which is the baseline as long as most pulses are alone
    template  None (h33_template_x1.csv), a CSV path (load_template), or (t_ns, v) arrays
    samples   the samples to fit, from xp, xa, xb, xc, xd, xe
    Returns (t, A, rms): time in frame samples, amplitude in codes, RMS residual of the fit in codes (large for
    a pile-up or a pulse unlike the template). Tags without a positive fit get NaN."""
    names = tuple(samples)
    if any(n not in SAMPLE_POS for n in names) or len(names) < 2:
        raise ValueError(f"samples must be two or more of {tuple(SAMPLE_POS)}")
    if len(tags) and any(n not in tags.dtype.names or np.any(tags[n] == NO_SAMPLE) for n in names):
        raise ValueError(f"the tags do not hold all of {names}: tags recorded before FPGA ID 0x48330004 hold xa "
                         "and xb only (use crossing_time)")
    if baseline is None:
        if not len(tags):
            baseline = 0.0
        elif "xp" not in tags.dtype.names or np.any(tags["xp"] == NO_SAMPLE):
            raise ValueError("baseline=None needs xp in the tags; give the baseline")
        else:
            baseline = float(np.median(tags["xp"]))
    tt, g = _template(template)
    if span_ns is None:
        span_ns = (tt[np.argmax(g >= 0.01)], tt[np.argmax(g)] + SAMPLE_NS)
    pos = SAMPLE_NS * np.array([SAMPLE_POS[n] for n in names], dtype=float)
    # fine table: row j is the template at the samples when xb comes d_j ns after t
    d = np.arange(span_ns[0], span_ns[1] + step_ns / 2, step_ns)
    G = np.interp(d[:, None] + pos[None, :], tt, g, left=0.0, right=0.0)
    Q = (G * G).sum(1)
    Q = np.where(Q > 0, Q, np.inf)
    C = max(1, int(round(0.25 / step_ns)))                       # coarse grid: every C-th row
    jc = np.arange(0, len(d), C)
    Y = np.stack([tags[n].astype(float) for n in names], 1) - np.reshape(np.asarray(baseline, float), (-1, 1))
    dt = np.full(len(tags), np.nan)
    for a in range(0, len(tags), chunk):
        y = Y[a:a + chunk]
        P = y @ G[jc].T
        S = np.where(P > 0, P * P / Q[jc], -np.inf)
        j0 = jc[np.argmax(S, 1)]
        ok = np.isfinite(S.max(1))
        idx = np.clip(j0[:, None] + np.arange(-C, C + 1)[None, :], 0, len(d) - 1)
        P = np.einsum("nk,njk->nj", y, G[idx])
        S = np.where(P > 0, P * P / Q[idx], -np.inf)
        b = np.argmax(S, 1)
        r = np.arange(len(y))
        jb = idx[r, b]
        # parabola through the scores at the best row and its neighbours
        jm, jp = np.clip(jb - 1, 0, len(d) - 1), np.clip(jb + 1, 0, len(d) - 1)
        s0, sm, sp = S[r, b], (y * G[jm]).sum(1) ** 2 / Q[jm], (y * G[jp]).sum(1) ** 2 / Q[jp]
        den = sm - 2 * s0 + sp
        frac = np.where((jm < jb) & (jp > jb) & (den < 0), 0.5 * (sm - sp) / np.where(den < 0, den, -1.0), 0.0)
        dt[a:a + chunk] = np.where(ok & np.isfinite(s0), d[jb] + np.clip(frac, -0.5, 0.5) * step_ns, np.nan)
    Gd = np.interp(np.nan_to_num(dt)[:, None] + pos[None, :], tt, g, left=0.0, right=0.0)
    q = (Gd * Gd).sum(1)
    A = np.where(np.isfinite(dt) & (q > 0), (Y * Gd).sum(1) / np.where(q > 0, q, 1.0), np.nan)
    rms = np.sqrt(((Y - np.nan_to_num(A)[:, None] * Gd) ** 2).mean(1))
    rms = np.where(np.isfinite(dt), rms, np.nan)
    return tags["sample"] - dt / SAMPLE_NS, A, rms


def sample_histogram(tags):
    """Clicks per frame sample (125 values)."""
    return np.bincount(tags["sample"], minlength=FRAME)[:FRAME]


def bin_histogram(tags, start, gate=(0, 5)):
    """Clicks per output bin: bin j is frame samples start + 5 j + gate[0] .. start + 5 j + gate[1] - 1
    (circular). Returns (counts of the 20 bins, clicks outside every gate)."""
    rel = (tags["sample"].astype(int) - start) % FRAME
    j, k = rel // 5, rel % 5
    ok = (j < NBINS) & (k >= gate[0]) & (k < gate[1])
    return np.bincount(j[ok], minlength=NBINS)[:NBINS], int((~ok).sum())


def emulate(x, thr, rearm, holdoff=0, negative=False):
    """The tagger's decisions on a stream of IN2 samples, as rtl/h33_tag.v makes them (starting disarmed): a list of
    (i, xa, xb, xc, xd, xp, xe), i the index of xb (the first sample at or above thr), in the order of the tag's
    words. Samples before the stream count as 0; a click whose xe is past the end of the stream is left out (the
    FPGA writes a tag when its xe has arrived)."""
    xs = [int(min(8191, -v) if negative else v) for v in np.asarray(x, dtype=np.int64)]
    at = lambda i: xs[i] if i >= 0 else 0
    out, armed, hold = [], False, 0
    for i, v in enumerate(xs):
        if armed and v >= thr and hold == 0:
            if i + 3 < len(xs):
                out.append((i, at(i - 1), v, xs[i + 1], xs[i + 2], at(i - 2), xs[i + 3]))
            armed, hold = False, holdoff
        else:
            if v < rearm:
                armed = True
            if hold:
                hold -= 1
    return out


# ---------------------------------------------------------------------------------- server (on the Red Pitaya)
def _marker(n_lost):
    """A marker record (one tag's size): n_lost tags lost, or a keep-alive with 0."""
    return np.array([MARKER, n_lost] + [0] * (TAG_WORDS - 2), dtype="<u4").tobytes()


def _pump(rp, send, poll=1e-3):
    """Copy the tagger's settings and then every new tag to send(bytes) until the receiver goes away. Returns
    (tags sent, tags lost)."""
    sent = lost = 0
    last = time.time()
    try:
        send((json.dumps(rp.tagger_settings()) + "\n").encode())
        rp.skip_tags()                                       # start with the tags from now on
        while True:
            words, n_lost = rp.read_tag_words()
            if n_lost:
                lost += n_lost
                send(_marker(n_lost))
            if len(words):
                sent += len(words) // TAG_WORDS
                send(words.astype("<u4").tobytes())
                last = time.time()
            else:
                if time.time() - last > 0.5:                 # keep-alive: shows a receiver that has gone away
                    send(_marker(0))
                    last = time.time()
                time.sleep(poll)
    except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
        pass
    return sent, lost


def serve(port=PORT, once=False):
    """TCP server: one client at a time."""
    import h33_pitaya as drv
    rp = drv.H33Pitaya()
    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    srv.bind(("", port))
    srv.listen(1)
    print(f"h33 tag server on port {port}", flush=True)
    while True:
        conn, peer = srv.accept()
        conn.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        print(f"client {peer[0]}", flush=True)
        sent, lost = _pump(rp, conn.sendall)
        conn.close()
        print(f"client gone: {sent} tags sent, {lost} lost", flush=True)
        if once:
            break


def serve_stdout():
    """The same stream on standard output, for `ssh board python3 h33_tags.py serve --stdout`."""
    import h33_pitaya as drv
    rp = drv.H33Pitaya()
    out = sys.stdout.buffer

    def send(b):
        out.write(b)
        out.flush()
    sent, lost = _pump(rp, send)
    print(f"{sent} tags sent, {lost} lost", file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------------- receiver (workstation)
class Receiver:
    """Reads the tag stream in a background thread: from a TCP server (host, port), or with ssh=True from
    `ssh host "cd remote_dir && python3 h33_tags.py serve --stdout"`."""

    def __init__(self, host, port=PORT, ssh=False, remote_dir="/root/h33", timeout=10.0):
        self.proc = self.sock = None
        if ssh:
            cmd = ["ssh", "-o", "BatchMode=yes", host, f"cd {remote_dir} && exec python3 h33_tags.py serve --stdout"]
            self.proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stdin=subprocess.DEVNULL, bufsize=0)
            self._recv = lambda: self.proc.stdout.read(1 << 16)
        else:
            self.sock = socket.create_connection((host, port), timeout=timeout)
            self.sock.settimeout(None)
            self._recv = lambda: self.sock.recv(1 << 16)
        self.chunks, self.lock, self.closed = [], threading.Lock(), False
        self.thread = threading.Thread(target=self._reader, daemon=True)
        self.thread.start()
        line, t_end = b"", time.time() + timeout
        while b"\n" not in line:
            if time.time() > t_end or (self.closed and not self.chunks):
                self.close()
                raise ConnectionError("no header from the tag server (is the H33 image loaded, does ssh work "
                                      "without a prompt?)")
            time.sleep(0.01)
            line += self._take()
        line, rest = line.split(b"\n", 1)
        self.settings = json.loads(line)
        self.words = stream_words_per_tag(self.settings)
        self.buf = rest

    def _reader(self):
        try:
            while True:
                c = self._recv()
                if not c:
                    break
                with self.lock:
                    self.chunks.append(c)
        except OSError:
            pass
        self.closed = True

    def _take(self):
        with self.lock:
            data, self.chunks = b"".join(self.chunks), []
        return data

    def read(self, seconds):
        """Tags received in the next `seconds` (and any received since the last call), and the number the server
        reported lost."""
        time.sleep(seconds)
        data = self.buf + self._take()
        rec = 4 * self.words
        n = len(data) // rec * rec
        self.buf = data[n:]
        return decode(np.frombuffer(data[:n], dtype="<u4"), self.words)

    def close(self):
        if self.sock is not None:
            self.sock.close()
        if self.proc is not None:
            self.proc.kill()
            self.proc.wait()


def receive(host, port=PORT, seconds=5.0, start=None, out=None, ssh=False, remote_dir="/root/h33", fit=False,
            template=None, baseline=None):
    rx = Receiver(host, port, ssh=ssh, remote_dir=remote_dir)
    print("tagger:", rx.settings)
    rx.read(0)                                      # drop what arrived while the header was read
    tags, lost = rx.read(seconds)
    rx.close()
    print(f"{len(tags)} tags received, {lost} lost in the FPGA ring")
    if len(tags):
        fr = unwrap_frames(tags["frame"])
        span = int(fr[-1] - fr[0]) + 1
        print(f"frames {int(fr[0])} .. {int(fr[-1])} ({span * 1e-6:.3f} s): {len(tags) / span:.4f} clicks per frame, "
              f"{len(tags) / (span * 1e-6):.0f} per second")
        h = sample_histogram(tags)
        print("clicks per frame sample (0..124):")
        for k in range(0, FRAME, 25):
            print("  " + " ".join(f"{v:7d}" for v in h[k:k + 25]))
        if start is not None:
            hb, outside = bin_histogram(tags, start)
            print(f"clicks per bin (bin 0 at frame sample {start}): {hb.tolist()}, outside {outside}")
        if rx.settings.get("threshold") is not None:
            tc = crossing_time(tags, rx.settings["threshold"])
            print(f"pulse height at the first sample above threshold: {tags['xb'].min()} .. {tags['xb'].max()} codes; "
                  f"interpolated crossing within the sample: RMS {8 * (tc - np.round(tc.mean())).std():.2f} ns")
        if fit and rx.words == 4:
            tf, amp, res = fit_time(tags, baseline=baseline, template=template)
            ok = np.isfinite(tf)
            print(f"template fit ({template or 'default template'}): {ok.sum()} of {len(tags)} tags; amplitude "
                  f"{np.nanmedian(amp):.0f} codes (spread {np.nanstd(amp):.0f}), residual "
                  f"{np.nanmedian(res):.1f} codes (median), time within the sample: RMS "
                  f"{8 * (tf[ok] - np.round(tf[ok].mean())).std():.2f} ns")
    if out:
        np.savez(out, tags=tags, lost=lost, settings=json.dumps(rx.settings))
        print(f"tags in {out}")
    return tags, lost


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("serve", help="stream the tags (run on the Red Pitaya)")
    a.add_argument("--port", type=int, default=PORT)
    a.add_argument("--once", action="store_true", help="exit when the first client leaves")
    a.add_argument("--stdout", action="store_true", help="write the stream to standard output (for ssh)")
    b = sub.add_parser("receive", help="receive and histogram the tags (run on the workstation)")
    b.add_argument("host", help="the board, or with --ssh its ssh destination (root@rp-xxxxxx.local)")
    b.add_argument("--ssh", action="store_true", help="run the server on the board through ssh and read its output")
    b.add_argument("--remote-dir", default="/root/h33", help="with --ssh: folder of h33_tags.py on the board")
    b.add_argument("--port", type=int, default=PORT)
    b.add_argument("--seconds", type=float, default=5.0)
    b.add_argument("--start", type=int, default=None, help="frame sample at which output bin 0 starts")
    b.add_argument("--out", default=None)
    b.add_argument("--fit", action="store_true", help="also fit the pulse template (fit_time) and print a summary")
    b.add_argument("--template", default=None, help="with --fit: template CSV (default h33_template_x1.csv)")
    b.add_argument("--baseline", type=float, default=None,
                   help="with --fit: IN2 baseline in codes after the polarity flip (default: median of xp)")
    args = ap.parse_args(argv)
    if args.cmd == "serve":
        serve_stdout() if args.stdout else serve(args.port, once=args.once)
    else:
        receive(args.host, args.port, args.seconds, args.start, args.out, ssh=args.ssh, remote_dir=args.remote_dir,
                fit=args.fit, template=args.template, baseline=args.baseline)


if __name__ == "__main__":
    main()

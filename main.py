#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads an irregularly sampled vibration series (timestamps in elapsed days,
positive amplitudes) and answers with one of five labels plus, for a change,
the time the baseline first departed.

    {"label": "sustained_rise" | "step_stable" | "spike_recovery"
              | "no_change" | "insufficient_data",
     "onset_time": <days> | null}

Pure Python 3 standard library. Reads one JSON line per .in file in
MAKEFUN_INPUT_DIR (default /input) and writes the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output), using the same stem.

Method (all analysis in log10 amplitude space, where multiplicative cycles
and noise become additive):

1. Floor readings. Inactive periods log very low "floor" readings (or none).
   They are split off at the largest gap in the sorted log-values (with a
   tight-low-cluster fallback), guarded so a genuinely low pre-change
   baseline is never mistaken for floor.
2. Insufficient data. Rules A/B of the brief, counted on active readings
   (glitches count): fewer than 15 active readings, or an active span under
   14 days.
3. Glitches. An isolated reading far above both neighbours is dropped,
   including at the ends (compared against its two nearest neighbours).
4. Smoothing. Centred rolling medians (window 7 for detection, 11 for
   baseline statistics) suppress cycles, noise and restart transients
   (which decay back to baseline within a few readings).
5. Baseline and threshold. The baseline level L0 is the median of the early
   smoothed series and the departure threshold adapts to its spread. When
   L0 sits far above the low end of the smoothed series, the early window
   already contains the rise (early onset / long series), so L0 is
   re-estimated from the earliest quarter of the pre-crossing span, splitting
   off any post-change cluster there first.
6. Onset. The first crossing of the smoothed series above L0 + threshold
   that stays elevated (median over the next 14 days still above it) is the
   candidate onset. A confirmed change needs >= 6 readings strictly before
   onset spanning >= 10 days and >= 7 at/after onset spanning >= 14 days.
7. Shape. From the post-onset thirds: a late level back near baseline with
   a high peak is a spike_recovery; a late level still well above the early
   post-onset level (or a rising late slope) is a sustained_rise; otherwise
   the level plateaus and it is a step_stable.
8. Tail rule (rule C). No confirmed change, but a clear upward departure
   only at the very end with 2-5 elevated readings inside 7 days, is
   insufficient_data. A transient that has decayed back to baseline by the
   last reading, or a return to an earlier high regime, does not trigger it.
9. Onset refinement. For a sustained rise the threshold crossing lags the
   true departure, most for slow or accelerating rises, so a parabola fitted
   to the post-onset log-levels is extrapolated back to the baseline (its
   vertex for a convex rise, its lower root otherwise), clamped to within
   14 days before the crossing.
"""

import glob
import json
import math
import os
import statistics
import sys


def med(xs):
    return statistics.median(xs)


def quant(xs, q):
    xs = sorted(xs)
    if not xs:
        return 0.0
    pos = q * (len(xs) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (pos - lo)


def iqr_sigma(xs):
    if len(xs) < 4:
        return 0.01
    return max((quant(xs, 0.75) - quant(xs, 0.25)) / 1.349, 0.01)


def split_low_cluster(vals):
    """Split sorted log-values at the largest gap (> 0.3 dex) in the lower
    75%; returns (lower, upper) or None."""
    ys = sorted(vals)
    n = len(ys)
    if n < 6:
        return None
    best_gap, best_i = 0.0, -1
    lim = max(1, int(0.75 * n))
    for i in range(min(lim, n - 1)):
        g = ys[i + 1] - ys[i]
        if g > best_gap:
            best_gap, best_i = g, i
    if best_gap > 0.30 and best_i >= 0:
        return ys[:best_i + 1], ys[best_i + 1:]
    return None


def classify(t, v):
    n = len(t)
    # Degenerate input can never be judged: too few readings, or the two
    # arrays disagree, is insufficient_data rather than a crash.
    if n < 2 or len(v) != n:
        return "insufficient_data", None
    y = [math.log10(x) for x in v]
    # ---- floor detection ----
    floor_thr = None
    sp = split_low_cluster(y)
    if sp is not None:
        lower, upper = sp
        if med(lower) < math.log10(0.15) and med(lower) < med(upper) - math.log10(2.0):
            floor_thr = (lower[-1] + upper[0]) / 2.0
    if floor_thr is None:
        ymin = min(y)
        cluster = sorted(x for x in y if x <= ymin + 0.15)
        rest = sorted(x for x in y if x > ymin + 0.15)
        if len(cluster) >= 5 and rest:
            top50 = sorted(y)[n // 2:]
            if 10 ** cluster[-1] < 0.15 and 10 ** cluster[-1] < 0.5 * med([10 ** x for x in top50]):
                floor_thr = (cluster[-1] + rest[0]) / 2.0
    active = [i for i in range(n) if floor_thr is None or y[i] > floor_thr]
    ta = [t[i] for i in active]
    ya = [y[i] for i in active]
    if len(active) < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    # ---- glitch removal: isolated reading far above both neighbours ----
    keep = [True] * len(active)
    for k in range(1, len(active) - 1):
        if ya[k] - max(ya[k - 1], ya[k + 1]) > 0.35 and abs(ya[k - 1] - ya[k + 1]) < 0.25:
            keep[k] = False
    # endpoints: a glitch at the first or last reading is judged against
    # its two nearest neighbours (a genuine step or rise at the edge is
    # never far above both of them, so it is kept).
    if len(active) >= 3:
        if ya[0] - max(ya[1], ya[2]) > 0.35 and abs(ya[1] - ya[2]) < 0.25:
            keep[0] = False
        if ya[-1] - max(ya[-2], ya[-3]) > 0.35 and abs(ya[-2] - ya[-3]) < 0.25:
            keep[-1] = False
    tc = [ta[k] for k in range(len(active)) if keep[k]]
    yc = [ya[k] for k in range(len(active)) if keep[k]]
    m = len(tc)
    if m < 15:
        return "insufficient_data", None
    # ---- smoothing ----
    def smooth(width):
        half = width // 2
        return [med(yc[max(0, j - half):min(m, j + half + 1)]) for j in range(m)]

    s = smooth(7)
    s11 = smooth(11)
    h = max(6, m // 2)
    q = max(6, m // 4)
    L0 = med(s11[:h])
    sig_iqr = iqr_sigma(s11[:q])
    d_s = max(1.5 * sig_iqr, 0.05)
    # ---- selective re-estimation when L0 is inflated by the rise ----
    low10 = quant(s11, 0.10)
    if L0 - low10 > math.log10(1.5):
        coarse = find_crossing(tc, s, L0, d_s)
        if coarse is not None:
            t_end = tc[0] + 0.25 * (tc[coarse] - tc[0])
        else:
            t_end = tc[0] + 0.25 * (tc[-1] - tc[0])
        sub = [s11[j] for j in range(m) if tc[j] <= t_end]
        if len(sub) >= 8:
            sp2 = split_low_cluster(sub)
            if sp2 is not None:
                sub = sp2[0]
            if len(sub) >= 6:
                L0 = med(sub)
                sig_iqr = iqr_sigma(sub)
                d_s = max(1.5 * sig_iqr, 0.05)
    # ---- first sustained crossing ----
    onset_idx = find_crossing(tc, s, L0, d_s)
    if onset_idx is None:
        smax = max(s)
        if smax - L0 > max(0.18, 3.5 * sig_iqr):
            for (a, b) in runs_above(s, tc, L0 + d_s):
                if b - a + 1 >= 3 and tc[b] - tc[a] >= 2:
                    return "spike_recovery", (tc[a - 1] + tc[a]) / 2.0 if a > 0 else tc[0]
        if rule_c(tc, yc, L0, sig_iqr, d_s):
            return "insufficient_data", None
        return "no_change", None
    n_pre = onset_idx
    n_post = m - onset_idx
    pre_span = (tc[onset_idx - 1] - tc[0]) if onset_idx >= 1 else 0
    post_span = tc[-1] - tc[onset_idx]
    if n_pre < 6 or pre_span < 10 or n_post < 7 or post_span < 14:
        if rule_c(tc, yc, L0, sig_iqr, d_s):
            return "insufficient_data", None
        return "no_change", None
    onset = (tc[onset_idx - 1] + tc[onset_idx]) / 2.0 if onset_idx > 0 else tc[0]
    label, onset = shape(tc, yc, s, L0, sig_iqr, onset_idx, onset)
    if label == "sustained_rise":
        onset = refine_onset(tc, s, L0, onset_idx, onset)
    return label, onset


def find_crossing(tc, s, L0, d_s):
    m = len(tc)
    for i in range(m):
        if s[i] > L0 + d_s:
            win = [s[j] for j in range(i, m) if tc[j] <= tc[i] + 14]
            if len(win) < 3:
                win = s[i:i + 7]
            if win and med(win) > L0 + d_s:
                return i
    return None


def runs_above(s, tc, thr):
    runs = []
    i = 0
    m = len(s)
    while i < m:
        if s[i] > thr:
            j = i
            while j + 1 < m and s[j + 1] > thr:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    return runs


def shape(tc, yc, s, L0, sig_iqr, onset_idx, onset):
    m = len(tc)
    t0, t1 = tc[onset_idx], tc[-1]
    span = t1 - t0

    def level(a, b):
        vals = [yc[i] for i in range(onset_idx, m) if a <= tc[i] < b]
        return med(vals) if vals else None

    P1 = level(t0, t0 + span / 3)
    P3 = level(t0 + 2 * span / 3, t1 + 1e-9)
    peak = max(max(s[onset_idx:]), max(yc[onset_idx:]))
    if P3 is not None and peak - L0 > max(0.18, 3.5 * sig_iqr) and P3 - L0 < max(0.10, 0.4 * (peak - L0)):
        return "spike_recovery", onset
    if P1 is not None and P3 is not None and P3 - P1 > max(0.08, 2.5 * sig_iqr):
        return "sustained_rise", onset
    tail = [(tc[i], yc[i]) for i in range(onset_idx, m) if tc[i] >= t0 + 0.6 * span]
    if len(tail) >= 5:
        xs = [p[0] for p in tail]
        ys_ = [p[1] for p in tail]
        mx = sum(xs) / len(xs)
        my = sum(ys_) / len(ys_)
        den = sum((x - mx) ** 2 for x in xs)
        if den > 0:
            slope = sum((x - mx) * (yy - my) for x, yy in tail) / den
            rise = slope * (xs[-1] - xs[0])
            if rise > 0.06:
                return "sustained_rise", onset
    return "step_stable", onset


def refine_onset(tc, s, L0, onset_idx, onset_cross):
    """Parabolic back-extrapolation of gradual rises: fit a parabola to the
    post-onset log-levels (first 60% of the post span); convex means the
    onset is the parabola's vertex, otherwise it is the root just below the
    crossing. Guarded to stay within 14 days before the crossing."""
    m = len(tc)
    npost = m - onset_idx
    if npost < 10:
        return onset_cross
    k = max(10, int(0.6 * npost))
    xs = tc[onset_idx:onset_idx + k]
    ys_ = s[onset_idx:onset_idx + k]
    mx = sum(xs) / len(xs)
    X = [x - mx for x in xs]
    S0 = float(len(X))
    S1 = sum(X)
    S2 = sum(x * x for x in X)
    S3 = sum(x ** 3 for x in X)
    S4 = sum(x ** 4 for x in X)
    T0 = sum(ys_)
    T1 = sum(x * yy for x, yy in zip(X, ys_))
    T2 = sum(x * x * yy for x, yy in zip(X, ys_))
    A = [[S0, S1, S2, T0], [S1, S2, S3, T1], [S2, S3, S4, T2]]
    try:
        for col in range(3):
            piv = max(range(col, 3), key=lambda r: abs(A[r][col]))
            A[col], A[piv] = A[piv], A[col]
            pv = A[col][col]
            if abs(pv) < 1e-12:
                return onset_cross
            A[col] = [v / pv for v in A[col]]
            for r in range(3):
                if r != col:
                    f = A[r][col]
                    A[r] = [a - f * b for a, b in zip(A[r], A[col])]
    except Exception:
        return onset_cross
    a0, a1, a2 = A[0][3], A[1][3], A[2][3]
    lo = onset_cross - 14
    if a2 > 0.0001:
        t_ref = mx - a1 / (2 * a2)
        if lo <= t_ref <= onset_cross - 0.5:
            return t_ref
        return onset_cross
    disc = a1 * a1 - 4 * a2 * (a0 - L0)
    if disc < 0 or abs(a2) < 1e-12:
        return onset_cross
    sq = math.sqrt(disc)
    roots = [mx + (-a1 - sq) / (2 * a2), mx + (-a1 + sq) / (2 * a2)]
    cands = [r for r in roots if lo <= r <= onset_cross - 0.5]
    if cands:
        return max(cands)
    return onset_cross


def rule_c(tc, yc, L0, sig_iqr, d_s):
    """Rule C: a clear upward departure only at the very end, with 2-5
    elevated active readings inside 7 days, is insufficient_data."""
    m = len(tc)
    thr = L0 + max(d_s, 0.08)
    tail = []
    i = m - 1
    while i >= 0 and len(tail) < 5 and yc[i] > thr:
        tail.append(i)
        i -= 1
    tail = tail[::-1]
    if 2 <= len(tail) <= 5:
        t_first = tc[tail[0]]
        t_last = tc[-1]
        t_pre = tc[tail[0] - 1] if tail[0] > 0 else tc[0]
        mid = (t_pre + t_first) / 2.0
        if yc[tail[-1]] <= L0 + d_s:
            return False
        # a restart transient decayed back to ~baseline by the last reading
        if yc[-1] <= L0 + max(d_s, 0.10):
            return False
        if t_last - mid < 7:
            return True
    return False


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    paths = sorted(glob.glob(os.path.join(in_dir, "*.in")))
    if not paths:
        sys.stderr.write("no .in file in %s\n" % in_dir)
        return 1
    os.makedirs(out_dir, exist_ok=True)
    for path in paths:
        stem = os.path.splitext(os.path.basename(path))[0]
        with open(path, "r", encoding="utf-8") as f:
            case = json.load(f)
        t = [float(x) for x in case.get("timestamps", [])]
        v = [float(x) for x in case.get("values", [])]
        label, onset = classify(t, v)
        if onset is not None:
            onset = min(max(onset, t[0]), t[-1])
            onset = round(onset, 4)
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

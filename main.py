"""Vibration trend classification and onset estimation.

Reads every ``*.in`` file in ``MAKEFUN_INPUT_DIR`` (default ``/input``).
Each file is one JSON object with ``timestamps`` (elapsed days) and
``values`` (vibration amplitudes).  For each input a matching ``*.out``
file is written to ``MAKEFUN_OUTPUT_DIR`` (default ``/output``) holding
one JSON line: ``{"label": ..., "onset_time": ...}`` where the label is
one of ``no_change``, ``step_stable``, ``sustained_rise``,
``spike_recovery`` or ``insufficient_data`` and ``onset_time`` is the
estimated start day of the change (``null`` when there is none, or when
there is not enough data to confirm one).  If the input directory does
not exist, JSON lines are read from stdin and answers written to stdout.

Method (standard library only, fully deterministic):

  * Everything is analysed in log space, because vibration changes are
    multiplicative: a doubling reads the same at any absolute level.
  * Readings taken while the machine was off (a low "floor" level, far
    below the active level) are removed run by run, so isolated floor
    singles and short off-periods cannot drag the baseline down.
  * The brief's insufficient-data rules are applied: too few active
    readings, too short an active span, or a departure that appears
    only in the last few readings with no time to confirm it.
  * A two-pass scan finds the first sustained upward departure from a
    robust (median) baseline; the second pass re-estimates the baseline
    from the clean pre-departure stretch only.
  * The post-departure shape is then split into a recovering spike, a
    step to a new stable level, or a sustained rise, using the tail
    level, the peak level and a binned log-space slope.  Onsets are
    walked back to the last baseline-level reading, with a
    flat-then-rising fit (or a back-extrapolation for one straight
    rise) for the rising case.
"""

import json
import math
import os
import sys

LN = math.log

# Multiplicative thresholds, in log units.
FLOOR_GAP = LN(1.6)      # min log gap that can separate floor from active
FLOOR_RATIO = LN(4.0)    # floor median must sit this far below active
DEP_LOOSE = LN(1.15)     # a reading counts as departing (pass 1)
DEP_STRICT = LN(1.20)    # a reading counts as departing (pass 2)
FWD_LOOSE = LN(1.08)     # forward-window confirmation level (pass 1)
FWD_STRICT = LN(1.12)    # forward-window confirmation level (pass 2)
WALKBACK = LN(1.09)      # "still at baseline" level for onset walk-back


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def smooth3(xs):
    """Median-of-3 filter: kills one-reading glitches, keeps edges."""
    n = len(xs)
    out = list(xs)
    for i in range(n):
        lo = xs[i - 1] if i > 0 else xs[i]
        hi = xs[i + 1] if i + 1 < n else xs[i]
        out[i] = median((lo, xs[i], hi))
    return out


def active_indices(ts, vs):
    """Indices of the active readings, with off-period floor removed.

    The floor level is found from the largest gap in the sorted log
    values.  A low candidate is only dropped when it forms an isolated
    single far below its active neighbours or a short run far below
    the active median; a long low stretch is a genuine level and stays.
    """
    n = len(vs)
    lv = [LN(v) for v in vs]
    order = sorted(range(n), key=lambda i: lv[i])
    slv = [lv[i] for i in order]
    gap, gap_at = 0.0, -1
    for i in range(min(int(0.92 * n), n - 1)):
        g = slv[i + 1] - slv[i]
        if g > gap:
            gap, gap_at = g, i
    if gap_at < 0 or gap <= FLOOR_GAP:
        return list(range(n))
    cut = 0.5 * (slv[gap_at] + slv[gap_at + 1])
    low = [x < cut for x in lv]
    n_low = sum(low)
    if n_low == 0 or n - n_low < 5 or n_low > 0.6 * n:
        return list(range(n))
    low_med = median([lv[i] for i in range(n) if low[i]])
    high_med = median([lv[i] for i in range(n) if not low[i]])
    if high_med - low_med < FLOOR_RATIO:
        return list(range(n))

    drop = [False] * n
    i = 0
    while i < n:
        if not low[i]:
            i += 1
            continue
        j = i
        while j < n and low[j]:
            j += 1
        run = range(i, j)
        run_span = ts[j - 1] - ts[i]
        run_med = median([lv[k] for k in run])
        if len(run) == 1:
            # Isolated low single: a floor reading only if the active
            # readings around it sit far above it.
            neigh = [lv[k] for k in range(max(0, i - 6), min(n, i + 7))
                     if k != i and not low[k]]
            if neigh and lv[i] < median(neigh) - LN(2.0):
                drop[i] = True
        elif run_span <= 10.0 and run_med < high_med - LN(3.0):
            for k in run:
                drop[k] = True
        i = j
    return [i for i in range(n) if not drop[i]]


def first_departure(at, f, base, dep_ln, fwd_ln):
    """First index departing from ``base`` and staying departed.

    Gate 1: a majority of the readings in the next 10 days sit above
    the forward level.  Gate 2 (for short spikes, which are a minority
    in their own forward window): a fresh run of >= 3 readings above
    the departure level, spanning >= 2 days, starting from baseline.
    Prefix sums keep the scan linear.
    """
    n = len(at)
    c_dep = base + dep_ln
    ind = [1 if x > base + fwd_ln else 0 for x in f]
    pref = [0] * (n + 1)
    for k in range(n):
        pref[k + 1] = pref[k] + ind[k]
    r = 0
    for i in range(5, n):
        if at[i - 1] - at[0] < 9.0:
            continue
        if f[i] <= c_dep:
            continue
        if r < i:
            r = i
        while r + 1 < n and at[r + 1] <= at[i] + 10.0:
            r += 1
        m = r - i + 1
        if m >= 2 and 2 * (pref[r + 1] - pref[i]) > m:
            return i
        k = i
        while k < n and f[k] > c_dep:
            k += 1
        if k - i >= 3 and at[k - 1] - at[i] >= 2.0:
            if f[i - 1] <= median(f[i:k]) - LN(1.2):
                return i
    return -1


def walk_back(at, f, base, i0):
    """Day the series last sat at baseline before index ``i0``."""
    thr = base + WALKBACK
    j = i0
    steps = 0
    while j > 0 and steps < 16 and f[j - 1] > thr:
        j -= 1
        steps += 1
    if j <= 0:
        return at[0]
    return 0.5 * (at[j - 1] + at[j])


def binned(at, f, i0, nbins):
    """Per-bin (centre, median, count) over the post-onset span."""
    t0, t1 = at[i0], at[-1]
    span = t1 - t0
    bins = [[] for _ in range(nbins)]
    for j in range(i0, len(at)):
        b = int((at[j] - t0) / span * nbins) if span > 0 else 0
        bins[min(b, nbins - 1)].append(f[j])
    out = []
    for b, vals in enumerate(bins):
        if vals:
            out.append((t0 + (b + 0.5) * span / nbins, median(vals), len(vals)))
    return out


def line_fit(xs, ys, ws):
    tw = float(sum(ws))
    mx = sum(w * x for w, x in zip(ws, xs)) / tw
    my = sum(w * y for w, y in zip(ws, ys)) / tw
    den = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
    slope = (sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys)) / den
             if den > 0 else 0.0)
    return slope, my - slope * mx


def rise_onset(at, f, i0, base):
    """Onset day of a sustained rise starting near index ``i0``.

    If the post-departure stretch rises on one straight line from the
    start, back-extrapolate that line (fitted in log space and in
    linear space; take the later crossing, since each fit is biased
    early under the other shape) to the pre-rise baseline.  Otherwise
    fit a flat-then-rising model on binned medians and walk back from
    its breakpoint to where the series leaves the plateau.
    """
    m = len(at)
    if m - i0 < 8 or at[-1] - at[i0] <= 0:
        return walk_back(at, f, base, i0)
    pts = binned(at, f, i0, 16)
    if len(pts) < 5:
        return walk_back(at, f, base, i0)
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    ws = [p[2] for p in pts]
    slope_all, icept_all = line_fit(xs, ys, ws)
    first = [p for p in pts if p[0] <= at[i0] + 0.3 * (at[-1] - at[i0])]
    if slope_all > 0 and len(first) >= 2:
        s1, _ = line_fit([p[0] for p in first], [p[1] for p in first],
                         [p[2] for p in first])
        if s1 >= 0.5 * slope_all:
            cands = []
            t_log = (base - icept_all) / slope_all
            if at[0] <= t_log <= at[i0]:
                cands.append(t_log)
            slope_lin, icept_lin = line_fit(at[i0:], [math.exp(y) for y in f[i0:]],
                                            [1] * (m - i0))
            if slope_lin > 0:
                t_lin = (math.exp(base) - icept_lin) / slope_lin
                if at[0] <= t_lin <= at[i0]:
                    cands.append(t_lin)
            if cands:
                return max(cands)
    # Flat-then-rising: choose the breakpoint minimising squared error
    # of [flat at the left mean] + [line through the right bins].
    best = None
    for k in range(2, len(pts) - 1):
        lw = sum(ws[:k])
        lmean = sum(w * y for w, y in zip(ws[:k], ys[:k])) / lw
        sse = sum(w * (y - lmean) ** 2 for w, y in zip(ws[:k], ys[:k]))
        slope, icept = line_fit(xs[k:], ys[k:], ws[k:])
        if slope <= 0:
            continue
        sse += sum(w * (y - (icept + slope * x)) ** 2
                   for w, x, y in zip(ws[k:], xs[k:], ys[k:]))
        if best is None or sse < best[0]:
            best = (sse, xs[k])
    if best is None:
        return walk_back(at, f, base, i0)
    tau = best[1]
    j = i0
    while j < m and at[j] < tau:
        j += 1
    return walk_back(at, f, base, max(j, i0 + 1))


def classify(ts, vs):
    n = len(ts)
    if n < 4:
        return "insufficient_data", None
    keep = active_indices(ts, vs)
    at = [ts[i] for i in keep]
    av = [vs[i] for i in keep]
    m = len(at)
    if m < 15:                                   # too few active readings
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:                    # active span too short
        return "insufficient_data", None
    f = smooth3([LN(v) for v in av])

    base1 = median(f[:min(12, m)])
    i1 = first_departure(at, f, base1, DEP_LOOSE, FWD_LOOSE)
    if i1 < 0:
        return tail_check(at, f, base1)
    base = median(f[:i1])
    i0 = first_departure(at, f, base, DEP_STRICT, FWD_STRICT)
    if i0 < 0:
        i0, base = i1, base1
    else:
        base = median(f[:i0])

    # A lasting change needs enough confirmed readings after it.
    if m - i0 < 7 or at[-1] - at[i0] < 14.0:
        return "insufficient_data", None

    pre = median(f[:i0])
    post_span = at[-1] - at[i0]
    tail = [f[j] for j in range(i0, m) if at[j] >= at[-1] - 0.25 * post_span]
    tail_level = median(tail) if len(tail) >= 3 else median(f[-3:])
    peak_level = max(f[i0:])
    tail_ratio = math.exp(tail_level - pre)
    peak_ratio = math.exp(peak_level - pre)

    # Spike: a multi-day hump well above baseline that recovers.
    thr = pre + LN(1.35)
    run_len = run_span = 0
    j = i0
    while j < m:
        if f[j] > thr:
            k = j
            while k < m and f[k] > thr:
                k += 1
            if at[k - 1] - at[j] > run_span:
                run_span, run_len = at[k - 1] - at[j], k - j
            j = k
        else:
            j += 1
    if (peak_ratio >= 1.45 and run_len >= 3 and run_span >= 2.0
            and tail_ratio <= max(1.32, 0.62 * peak_ratio)):
        return "spike_recovery", round(walk_back(at, f, base, i0), 4)

    if tail_ratio < 1.15:
        return "no_change", None

    # Step vs rise: total log climb of the binned post-onset medians.
    pts = binned(at, f, i0, 10)
    total = 0.0
    if len(pts) >= 2:
        slope, _ = line_fit([p[0] for p in pts], [p[1] for p in pts],
                            [p[2] for p in pts])
        total = slope * post_span
    if total >= LN(1.22):
        return "sustained_rise", round(rise_onset(at, f, i0, base), 4)
    return "step_stable", round(walk_back(at, f, base, i0), 4)


def tail_check(at, f, base):
    """No confirmed departure: a short elevated tail is unconfirmable."""
    m = len(at)
    run = 0
    j = m - 1
    while j >= 0 and f[j] > base + LN(1.20):
        run += 1
        j -= 1
    start = j + 1
    if 2 <= run <= 5 and start > 0 and f[-1] > base + LN(1.15):
        before = f[max(0, start - 6):start]
        if before and median(before) <= base + LN(1.10):
            onset_mid = 0.5 * (at[start - 1] + at[start])
            if at[-1] - onset_mid < 7.0:
                return "insufficient_data", None
    return "no_change", None


def solve(data):
    ts = [float(x) for x in data["timestamps"]]
    vs = [float(x) for x in data["values"]]
    pairs = sorted(zip(ts, vs), key=lambda p: p[0])
    ts = [p[0] for p in pairs]
    pos = [v for v in vs if v > 0]
    if not pos:
        return "insufficient_data", None
    floor_v = 0.5 * min(pos)
    vs = [v if v > 0 else floor_v for _, v in pairs]
    try:
        label, onset = classify(ts, vs)
    except Exception:
        return "insufficient_data", None
    if onset is not None:
        onset = min(max(onset, ts[0]), ts[-1])
    return label, onset


def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    label, onset = solve(data)
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    if os.path.isdir(in_dir):
        os.makedirs(out_dir, exist_ok=True)
        for fn in sorted(os.listdir(in_dir)):
            if fn.endswith(".in"):
                process_file(os.path.join(in_dir, fn),
                             os.path.join(out_dir, fn[:-3] + ".out"))
        return
    out = sys.stdout
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        label, onset = solve(json.loads(line))
        out.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()

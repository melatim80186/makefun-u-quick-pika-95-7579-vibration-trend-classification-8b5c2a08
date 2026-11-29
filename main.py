"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (<id>.in) and writes
one JSON line per case to MAKEFUN_OUTPUT_DIR (<id>.out):

    {"label": "<one of the five labels>", "onset_time": <number or null>}

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Standard library only, fully deterministic
(no randomness, no time, no dict-order dependence), O(n log n).

Method, in order:
  1. Split readings into low floor (inactive) and active by the largest
     log-gap in the low end of the value distribution.
  2. Rules A/B on the active set: fewer than 15 active readings, or an
     active span under 14 days, is insufficient_data regardless of shape.
  3. Drop isolated sensor glitches (rolling median + neighbour agreement,
     so a genuine step boundary is never eaten).
  4. Best single change-point on log-values (L2 split via prefix sums),
     gated by a minimum level shift and an early-post overlap check
     (a shift in the mix of recurring operating levels is not a change).
  5. Elevated runs of a centred median-smoothed series, with a
     noise-adaptive threshold.  Onset is the first reading of the run
     confirmed by the next reading (so a step across a gap is dated at
     the first post-gap reading, not when the smoother catches up).
  6. Shape from the run: a run that ends and recovers to the baseline
     is a spike_recovery (multi-reading, multi-day, peak not at its
     start, so a restart transient is not a spike); a run that reaches
     the end is a step_stable when it reaches half its elevation
     quickly, else a sustained_rise (whose onset is then refined by
     extrapolating a quadratic fit of the rise back to the baseline,
     which is what recovers the onset of a slow or accelerating rise).
  7. A departure that only shows 2-5 elevated readings at the very
     end, under 7 days from its midpoint to the last reading, is rule C
     insufficient_data.  A change is only confirmed with >=6 readings
     strictly before onset spanning >=10 days and >=7 readings at/after
     onset spanning >=14 days; otherwise it is not a change.
"""

import json
import math
import os

MIN_SHIFT = 0.15      # log units: smallest real level shift (drift is ~0.11)
MIN_PRE = 6           # readings strictly before onset
MIN_PRE_SPAN = 10.0   # days spanned before onset
MIN_POST = 7          # readings at/after onset
MIN_POST_SPAN = 14.0  # days spanned at/after onset
GLITCH_LOG = 1.5      # log-ratio from the local median that marks a glitch


def _median(sorted_vals):
    n = len(sorted_vals)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return sorted_vals[m]
    return 0.5 * (sorted_vals[m - 1] + sorted_vals[m])


def _mad_sigma(vals):
    """Robust sigma (1.4826 * MAD) of a list of numbers."""
    if not vals:
        return 0.0
    med = _median(sorted(vals))
    dev = sorted(abs(x - med) for x in vals)
    return 1.4826 * _median(dev)


def _active_indices(v):
    """Indices of active readings; the rest are low floor (inactive) readings."""
    n = len(v)
    vs = sorted(v)
    q50 = _median(vs)
    m0 = vs[0]
    if m0 <= 0:
        return list(range(n))
    # No floor cluster when the low end is not clearly separated from the bulk.
    if m0 * 1.8 >= 0.5 * q50:
        return list(range(n))
    # Largest log-gap between consecutive values inside [m0, q50], where
    # the gap lands near the bulk (upper value >= 0.3 * median).  The old
    # rule (prev >= 1.5 * m0) ignored the true floor->baseline gap when
    # there is a single floor reading, and then cut inside the active
    # bulk instead, misclassifying the whole baseline as floor.
    cut = m0 * 1.8
    best = 1.5
    prev = None
    for x in vs:
        if x > q50:
            break
        if prev is not None and x >= 0.3 * q50 and x > prev:
            r = x / prev
            if r > best:
                best = r
                cut = (prev * x) ** 0.5
        prev = x
    return [i for i in range(n) if v[i] > cut]


def _clean(ta, va):
    """Drop isolated glitches from the active series (analysis only).

    A reading is a glitch when it sits far from the median of its
    neighbours AND its immediate neighbours agree with each other, so
    the first reading after a genuine step (neighbours disagree) is kept.
    Timestamps of dropped readings are kept by the caller for rule B.
    """
    n = len(va)
    keep = [True] * n
    for j in range(n):
        nb = []
        for k in (j - 3, j - 2, j - 1, j + 1, j + 2, j + 3):
            if 0 <= k < n:
                nb.append(va[k])
        if not nb:
            continue
        med = _median(sorted(nb))
        if med <= 0 or va[j] <= 0:
            continue
        if abs(math.log(va[j]) - math.log(med)) <= GLITCH_LOG:
            continue
        pv = va[j - 1] if j > 0 else None
        nx = va[j + 1] if j < n - 1 else None
        if pv is not None and nx is not None:
            if abs(math.log(pv) - math.log(nx)) < 0.7:
                keep[j] = False
        elif pv is not None:
            if abs(math.log(va[j]) - math.log(pv)) > GLITCH_LOG:
                keep[j] = False
        elif nx is not None:
            if abs(math.log(va[j]) - math.log(nx)) > GLITCH_LOG:
                keep[j] = False
    return ([ta[j] for j in range(n) if keep[j]],
            [va[j] for j in range(n) if keep[j]])


def _best_split(y):
    """Best single L2 split of log-values. Returns (k, shift) or (None, 0).

    k is the first index of the post segment; pre has >=6 and post >=7
    readings.  shift is the absolute difference of the segment means.
    """
    m = len(y)
    p1 = [0.0]
    p2 = [0.0]
    for val in y:
        p1.append(p1[-1] + val)
        p2.append(p2[-1] + val * val)

    def sse(a, b):
        nn = b - a
        if nn <= 0:
            return 0.0
        s1 = p1[b] - p1[a]
        s2 = p2[b] - p2[a]
        c = s2 - s1 * s1 / nn
        return c if c > 0.0 else 0.0

    best_k = -1
    best_c = sse(0, m)
    for k in range(MIN_PRE, m - MIN_POST + 1):
        c = sse(0, k) + sse(k, m)
        if c < best_c - 1e-12:
            best_c = c
            best_k = k
    if best_k < 0:
        return None, 0.0
    shift = abs((p1[m] - p1[best_k]) / (m - best_k)
                - p1[best_k] / best_k)
    return best_k, shift


def _quad_extrapolate(ts, ys, lpre, t_lo, t_hi):
    """Onset of a rise by extrapolating a quadratic fit back to baseline.

    Fits a quadratic to the RAW VALUES (not log) over [t_lo, t_hi] and
    returns the largest t <= t_hi where the fit equals the baseline value.
    A rise linear in value is exactly linear here, so the fit
    extrapolates back cleanly; in log space the same rise is concave and
    a quadratic fit undershoots the onset.  t0 is the midpoint of the
    window.
    """
    pts = [(t, math.exp(y)) for t, y in zip(ts, ys) if t_lo <= t <= t_hi]
    if len(pts) < 6:
        return None
    t0 = 0.5 * (pts[0][0] + pts[-1][0])
    # Normal equations for [1, u, u^2] (u = t - t0), solved by elimination.
    s = [0.0] * 5  # sums of u^0..u^4
    r = [0.0] * 3  # sums of y*u^0..u^2
    for t, y in pts:
        u = t - t0
        p = 1.0
        for i in range(5):
            s[i] += p
            if i < 3:
                r[i] += p * y
            p *= u
    # 3x3 system [[s0,s1,s2],[s1,s2,s3],[s2,s3,s4]] * c = r
    a = [[s[0], s[1], s[2], r[0]],
         [s[1], s[2], s[3], r[1]],
         [s[2], s[3], s[4], r[2]]]
    for col in range(3):
        piv = max(range(col, 3), key=lambda rr: abs(a[rr][col]))
        if abs(a[piv][col]) < 1e-12:
            return None
        a[col], a[piv] = a[piv], a[col]
        for rr in range(col + 1, 3):
            f = a[rr][col] / a[col][col]
            for cc in range(col, 4):
                a[rr][cc] -= f * a[col][cc]
    c = [0.0] * 3
    for rr in (2, 1, 0):
        c[rr] = (a[rr][3] - sum(a[rr][cc] * c[cc]
                                for cc in range(rr + 1, 3))) / a[rr][rr]
    # Solve c0 + c1*u + c2*u^2 = baseline value for u; take the root
    # where the fitted curve is RISING through the baseline (the onset).
    d0 = c[0] - math.exp(lpre)
    roots = []
    if abs(c[2]) < 1e-12:
        if abs(c[1]) > 1e-12:
            roots.append(-d0 / c[1])
    else:
        disc = c[1] * c[1] - 4 * c[2] * d0
        if disc < 0:
            return None
        sq = math.sqrt(disc)
        roots.append((-c[1] - sq) / (2 * c[2]))
        roots.append((-c[1] + sq) / (2 * c[2]))
    best = None
    for u in roots:
        tt = t0 + u
        if t_lo - 60.0 <= tt <= t_hi:
            slope = c[1] + 2 * c[2] * u
            if slope > 0 and (best is None or tt > best):
                best = tt
    return best


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    act = _active_indices(v)
    na = len(act)
    # Rule A: fewer than 15 active readings (glitches count, floor does not).
    if na < 15:
        return "insufficient_data", None
    tact = [t[i] for i in act]
    # Rule B: active span under 14 days (glitch timestamps count).
    if tact[-1] - tact[0] < 14.0:
        return "insufficient_data", None
    va = [v[i] for i in act]
    tc, vc = _clean(tact, va)
    if len(vc) < 15:
        return "insufficient_data", None
    y = [math.log(x) for x in vc]
    m = len(y)

    k, shift = _best_split(y)
    if k is not None:
        lpre = _median(sorted(y[:k]))
    else:
        ys = sorted(y)
        lpre = ys[int(0.20 * m)]
    # Mix-shift guard: if the first post-split readings mostly sit inside
    # the pre segment's central range, the "shift" is a change in the mix
    # of recurring operating levels, not a level change.
    mix_shift = False
    if k is not None and shift >= MIN_SHIFT:
        pre = sorted(y[:k])
        lo = pre[int(0.10 * k)]
        hi = pre[min(k - 1, int(0.90 * k))]
        early = y[k:k + 7]
        if early:
            inside = sum(1 for z in early if lo <= z <= hi)
            if inside >= 0.6 * len(early):
                mix_shift = True

    # Centred median smoothing (window 7) for onset/shape work.
    sm = []
    for i in range(m):
        a = max(0, i - 3)
        b = min(m, i + 4)
        sm.append(_median(sorted(y[a:b])))
    peak = max(sm)
    elev = peak - lpre
    if elev < MIN_SHIFT:
        return "no_change", None
    # Noise-adaptive threshold: high enough that baseline wobble (two
    # operating levels, cycles) does not start a run, low enough that a
    # small step still starts one.  Capped at 40% of the elevation.
    sig = _mad_sigma(sm[:k]) if k is not None else _mad_sigma(sm)
    eps = max(0.05, 3.0 * sig, 0.08 * elev)
    eps = min(eps, 0.4 * elev)
    thr = lpre + eps

    # Elevated runs of the smoothed series; merge runs split by <=2 dips.
    runs = []
    i = 0
    while i < m:
        if sm[i] > thr:
            j = i
            gap = 0
            while j + 1 < m:
                if sm[j + 1] > thr:
                    j += 1
                    gap = 0
                elif gap < 2:
                    gap += 1
                    j += 1
                else:
                    break
            while j > i and sm[j] <= thr:
                j -= 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    if not runs:
        return "no_change", None

    def run_area(r):
        a, b = r
        return sum(sm[q] - thr for q in range(a, b + 1))

    runs.sort(key=run_area, reverse=True)
    rule_c = False
    for (a, b) in runs:
        # Onset: first reading of the run confirmed by the next one
        # (search back a few readings: the smoother lags a step across
        # a gap, the first post-gap reading is the onset).
        onset_idx = None
        for j in range(max(0, a - 5), b + 1):
            if y[j] > thr and (j + 1 >= m or y[j + 1] > thr):
                onset_idx = j
                break
        if onset_idx is None:
            onset_idx = a
        onset = tc[onset_idx]
        pre_idx = [q for q in range(m) if tc[q] < onset]
        if len(pre_idx) < MIN_PRE:
            continue
        if tc[pre_idx[-1]] - tc[pre_idx[0]] < MIN_PRE_SPAN:
            continue
        post_idx = [q for q in range(m) if tc[q] >= onset]
        n_post = len(post_idx)
        span_post = (tc[post_idx[-1]] - onset) if n_post else 0.0
        mid = lpre + 0.5 * elev
        tail = [q for q in post_idx if y[q] > mid]
        if n_post < MIN_POST or span_post < MIN_POST_SPAN:
            # Thin tail at the very end: rule C if it is a short elevated
            # tail (2-5 readings) whose midpoint is under 7 days from the
            # last active reading, and it stays elevated to the end.
            if (2 <= len(tail) <= 5 and b == m - 1
                    and y[-1] > lpre + 0.3 * elev):
                first_tail_t = tc[tail[0]]
                last_pre_t = None
                for tt in tact:
                    if tt < first_tail_t:
                        last_pre_t = tt
                    else:
                        break
                if last_pre_t is not None:
                    mid_t = 0.5 * (last_pre_t + first_tail_t)
                    if tact[-1] - mid_t < 7.0:
                        rule_c = True
            continue
        # The run reaches the end: step or rise.  The run ends early:
        # a spike, if it recovers to the baseline.
        if b < m - 1:
            after = [q for q in range(b + 1, m)]
            if after:
                l_after = _median(sorted(y[q] for q in after))
                l_pk = max(y[q] for q in range(a, b + 1))
                # "Mostly recovered": the post-run level is back within
                # 35% of the peak elevation above the baseline.
                if l_after - lpre < 0.35 * (l_pk - lpre):
                    # Multi-reading, multi-day elevation, peak not at its
                    # start (a restart transient peaks at its start).
                    pk = max(range(a, b + 1), key=lambda q: sm[q])
                    if (tc[b] - tc[a] >= 2.5 and (b - a + 1) >= 3
                            and pk - a >= max(1, (b - a) // 4)):
                        return "spike_recovery", onset
            continue
        # Step vs rise: how fast the run reaches half its late elevation.
        third = max(1, n_post // 3)
        l_late = _median(sorted(y[q] for q in post_idx[2 * third:]))
        # Peak from the RAW values over the run: the smoothed peak
        # underestimates a brief spike (the median window dilutes it).
        l_peak = max(y[q] for q in range(a, b + 1))
        # A spike whose run merged to the end: late level back near the
        # baseline (within 35% of the peak elevation) and the peak in
        # the first two thirds but not at the very start (an overshoot
        # right after a step peaks at the start).
        pk = max(range(a, b + 1), key=lambda q: y[q])
        if (l_late - lpre < 0.35 * (l_peak - lpre)
                and max(1, (b - a) // 10) <= pk - a < 2 * (b - a) // 3
                and tc[b] - tc[a] >= 2.5 and (b - a + 1) >= 3):
            return "spike_recovery", onset
        if mix_shift:
            continue
        # Refine the onset BEFORE the step/rise decision: a slow rise is
        # detected late, and the late onset compresses the half-elevation
        # ratio so the rise looks like a step.  Fit the quadratic over
        # the early part of the run only (the later part saturates in log)
        # and extrapolate back to the baseline.
        onset2 = onset
        est = _quad_extrapolate(tc, y, lpre, onset - 5.0,
                                onset + 0.35 * max(span_post, 1.0))
        if est is not None and est < onset:
            pre2 = [q for q in range(m) if tc[q] < est]
            if len(pre2) >= MIN_PRE and pre2 and (
                    tc[pre2[-1]] - tc[pre2[0]] >= MIN_PRE_SPAN):
                onset2 = est
        half = lpre + 0.5 * (l_late - lpre)
        t_half = None
        for q in range(onset_idx, m):
            if sm[q] > half:
                t_half = tc[q]
                break
        if t_half is None:
            t_half = tc[onset_idx]
        ratio = (t_half - onset2) / max(tc[-1] - onset2, 1e-9)
        # A decelerating rise reaches half elevation fast (like a step)
        # but KEEPS climbing: the late level sits well above the middle
        # level.  A step's plateau is flat, so late ~= middle.  Either
        # signal alone marks a rise.
        l_mid = _median(sorted(y[q] for q in post_idx[third:2 * third]))
        d_med = l_late - l_mid
        if ratio < 0.27 and d_med < 0.20:
            return "step_stable", onset
        return "sustained_rise", onset2
    if rule_c:
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label,
               "onset_time": None if onset is None else round(onset, 4)}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()

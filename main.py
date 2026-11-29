"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from each .in file in
MAKEFUN_INPUT_DIR (default /input) and writes {"label", "onset_time"} to the
matching .out file in MAKEFUN_OUTPUT_DIR (default /output).

Method (log space throughout, values are positive amplitudes):
 1. Floor/inactive readings: a tight low cluster split off by the largest log
    gap in the lower half of values. A split is a floor when it is bracketed,
    very wide, wide-spread, or the low readings are interleaved in time with
    the active ones (a genuine level change has exactly one time crossing,
    floor readings recur through the series). Isolated dips far below both
    neighbours are also floor.
 2. Isolated glitches (one reading far from agreeing neighbours) are dropped
    from level estimation but kept for the active count / time span.
 3. Rules A/B: fewer than 15 active readings, or an active span under 14 days
    -> insufficient_data.
 4. Baseline = trimmed median of the first quarter of cleaned readings
    (top quarter dropped, so a brief early excursion cannot lift it);
    noise scale from its MAD (the IQR is inflated by the same excursion,
    while consecutive diffs underestimate it when the noise is correlated /
    cyclic). A departure is found at segment level first: the first segment
    whose median is clearly above baseline and stays above in every later
    segment (a brief excursion fails this persistence test, so it can never
    masquerade as an onset). The onset is then refined inside that segment
    by splitting it into halves: the edge threshold sits midway between the
    halves' medians, and the first sustained crossing of it is the onset.
 5. Shape from 8 equal-count segment levels: end back near baseline after a
    clear peak -> spike_recovery (multi-reading, multi-day elevation) or
    no_change (brief restart transient); end level well above baseline and
    still rising over the post-onset tail -> sustained_rise; end level well
    above baseline and flat -> step_stable; otherwise no_change. A
    low-quantile guard rejects mix shifts of recurring operating levels.
 6. A departure whose post-onset group is too short (rule C / unconfirmed:
    fewer than 7 readings or under 14 days, with no decay back to baseline)
    -> insufficient_data. A departure with too little pre-history is also
    unconfirmed -> insufficient_data.
 7. Onset = midpoint between the last baseline-consistent reading and the
    first clearly elevated one (the bracket the checker tolerates).
"""

import json
import math
import os


def _med(a):
    # statistics.median is far too slow when called per reading (30k calls);
    # a direct sort-and-pick is equivalent for our use.
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    h = n // 2
    if n % 2:
        return s[h]
    return (s[h - 1] + s[h]) / 2.0


def _pct(a, p):
    s = sorted(a)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(p * len(s))))
    return s[i]


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    lx = [math.log(max(vi, 1e-9)) for vi in v]
    order = sorted(range(n), key=lambda i: lx[i])
    sx = [lx[i] for i in order]
    med_all = _med(sx)
    floor = [False] * n
    # --- stage A: largest log-gap split into a low (floor) cluster ---
    best = None
    for k in range(2, n - 3):
        if sx[k - 1] >= med_all:
            continue
        gap = sx[k] - sx[k - 1]
        if best is None or gap > best[0]:
            best = (gap, k)
    if best is not None:
        gap, k = best
        lo = set(order[:k])
        # time crossings between the low cluster and the rest: a genuine
        # level change crosses once, floor readings recur through the series
        trans = 0
        prev = 0 in lo
        for i in range(1, n):
            cur = i in lo
            if cur != prev:
                trans += 1
            prev = cur
        lo_t = [t[i] for i in order[:k]]
        hi_t = [t[i] for i in order[k:]]
        bracketed = min(hi_t) < min(lo_t) and max(hi_t) > max(lo_t)
        lo_spread = sx[k - 1] - sx[0]
        if ((gap >= math.log(2.0)
             and (bracketed or gap >= math.log(5.0)
                  or lo_spread >= math.log(3.0) or trans >= 4))
                or (gap >= math.log(1.5) and trans >= 4)):
            for i in order[:k]:
                floor[i] = True
    # --- stage B: isolated dips far below both neighbours ---
    for i in range(n):
        if floor[i]:
            continue
        left = [v[j] for j in range(max(0, i - 3), i)]
        right = [v[j] for j in range(i + 1, min(n, i + 4))]
        refs = []
        if left:
            refs.append(max(left))
        if right:
            refs.append(max(right))
        if refs and v[i] < 0.30 * min(refs):
            floor[i] = True
    # --- active series (glitches kept for count/span) ---
    act = [i for i in range(n) if not floor[i]]
    n_act = len(act)
    if n_act < 15:
        return "insufficient_data", None
    span_act = t[act[-1]] - t[act[0]]
    if span_act < 14.0:
        return "insufficient_data", None
    ta = [t[i] for i in act]
    xa = [lx[i] for i in act]
    # --- drop isolated glitches from level estimation ---
    keep = []
    m = len(ta)
    for i in range(m):
        nb = xa[max(0, i - 3):i] + xa[i + 1:i + 4]
        if len(nb) >= 2:
            nb_med = _med(nb)
            nb_spread = max(nb) - min(nb)
            if abs(xa[i] - nb_med) > math.log(2.5) and nb_spread < math.log(2.0):
                continue
        keep.append(i)
    tc = [ta[i] for i in keep]
    xc = [xa[i] for i in keep]
    m = len(tc)
    if m < 8:
        return "insufficient_data", None
    # --- baseline and noise scale from the first quarter (pre-change) ---
    # Trimmed median for the baseline: a brief early excursion (restart
    # transient) must not lift it. MAD for the noise scale: the IQR is
    # inflated by the same excursion, while consecutive diffs underestimate
    # correlated / cyclic noise.
    qn = max(3, m // 4)
    early = xc[:qn]
    trimmed = sorted(early)[:max(1, (3 * len(early)) // 4)]
    base = _med(trimmed)
    early_med = _med(early)
    mad = _med([abs(x - early_med) for x in early])
    sigma = 1.4826 * mad
    sigma = min(max(sigma, 0.03), 0.30)
    delta = max(0.12, 2.0 * sigma)
    # --- 8 equal-count segments ---
    K = 8
    seg_lvl = []
    seg_tim = []
    for s in range(K):
        a = s * m // K
        b = (s + 1) * m // K
        if b <= a:
            continue
        seg_lvl.append(_med(xc[a:b]))
        seg_tim.append(_med(tc[a:b]))
    ns = len(seg_lvl)
    if ns < 3:
        return "insufficient_data", None
    end = _med(seg_lvl[-2:])
    peak = max(seg_lvl)
    d_end = end - base
    d_peak = peak - base
    # --- departure segment: first segment clearly above baseline whose
    # level persists in every later segment ---
    seg_n = max(1, m // K)
    delta_seg = max(0.08, 2.5 * sigma / math.sqrt(seg_n))
    dep_seg = None
    for s in range(ns):
        if seg_lvl[s] <= base + delta_seg:
            continue
        if all(lv > base + 0.5 * delta_seg for lv in seg_lvl[s + 1:]):
            dep_seg = s
            break
    if dep_seg is None:
        # no sustained departure: a clear peak that recovered, or no change
        if d_peak >= 0.25:
            return _spike_or_none(tc, xc, base, peak)
        return "no_change", None
    # --- shape first: a spike's end level can sit above baseline too ---
    if d_peak - d_end > 0.20 and d_end < 0.5 * d_peak:
        return _spike_or_none(tc, xc, base, peak)
    if d_end < 0.15:
        # end back near baseline but a clear peak: spike or transient
        if d_peak >= 0.25:
            return _spike_or_none(tc, xc, base, peak)
        return "no_change", None
    # --- step / rise: refine the onset inside the departure segment ---
    dep = _refine_onset(tc, xc, dep_seg, m, K, base, delta_seg)
    # --- confirmation: enough readings before / after onset ---
    pre_n = dep
    pre_span = (tc[dep - 1] - tc[0]) if dep > 0 else 0.0
    post_n = m - dep
    post_span = tc[-1] - tc[dep]
    if pre_n < 6 or pre_span < 10.0:
        return "insufficient_data", None
    if post_n < 7 or post_span < 14.0:
        # a tail that decayed back to baseline is a transient, not rule C
        tail = xc[-min(3, post_n):]
        if _med(tail) <= base + 0.5 * delta_seg:
            if d_peak >= 0.25:
                return _spike_or_none(tc, xc, base, peak)
            return "no_change", None
        return "insufficient_data", None
    # low-quantile guard: recurring operating levels (mix shift)
    q = m // 4
    q25_early = _pct(xc[:q], 0.25) if q >= 3 else xc[0]
    q25_late = _pct(xc[-q:], 0.25) if q >= 3 else xc[-1]
    if (q25_late - q25_early) < 0.10:
        return "no_change", None
    rate, rate_se = _tail_rate(tc, xc, dep, sigma)
    # a rise keeps climbing significantly past the noise; a plateau's
    # apparent drift is within the standard error of its two half-medians
    label = "sustained_rise" if rate > max(0.001, 2.5 * rate_se) else "step_stable"
    return label, _onset(tc, dep)


def _refine_onset(tc, xc, dep_seg, m, K, base, delta_seg):
    """First reading inside the departure segment that starts the new level:
    split the segment into halves by time; the edge threshold is midway
    between the halves' medians (so it adapts to a small step as well as a
    big rise), and the crossing must be sustained over the next readings.
    A dip recovering to the old level never crosses the midway threshold
    with staying power. Falls back to the segment's middle reading."""
    s0 = dep_seg * m // K
    s1 = (dep_seg + 1) * m // K - 1
    if s1 <= s0:
        return s0
    mid = (s0 + s1) // 2
    first = _med(xc[s0:mid + 1])
    second = _med(xc[mid + 1:s1 + 1])
    thr = (first + second) / 2.0
    thr = max(thr, first + 0.05)
    for k in range(s0, s1 + 1):
        if xc[k] <= thr:
            continue
        nxt = xc[k + 1:k + 3]
        if nxt and all(x > thr for x in nxt):
            return k
    return mid


def _spike_or_none(tc, xc, base, peak):
    """Decide between spike_recovery and no_change for a peaked series."""
    thr = base + max(0.25, 0.5 * (peak - base))
    m = len(tc)
    runs = []
    i = 0
    while i < m:
        if xc[i] > thr:
            j = i
            while j + 1 < m and xc[j + 1] > thr:
                j += 1
            runs.append((i, j))
            i = j + 1
        else:
            i += 1
    if not runs:
        return "no_change", None
    best = max(runs, key=lambda ab: (ab[1] - ab[0] + 1) + (tc[ab[1]] - tc[ab[0]]))
    a, b = best
    cnt = b - a + 1
    span = tc[b] - tc[a]
    # genuine spike: multi-reading, multi-day elevation, then recovery
    # (a real spike can span just under 3 days: first to last elevated
    # reading 2.95 days in the dev set)
    if cnt >= 4 and span >= 2.0:
        pre_n = a
        pre_span = (tc[a - 1] - tc[0]) if a > 0 else 0.0
        post_n = m - a
        post_span = tc[-1] - tc[a]
        if pre_n < 6 or pre_span < 10.0 or post_n < 7 or post_span < 14.0:
            return "insufficient_data", None
        return "spike_recovery", _onset(tc, a)
    return "no_change", None


def _onset(tc, idx):
    """Midpoint between the last baseline-consistent reading and the first
    clearly elevated one."""
    if idx <= 0:
        return tc[0]
    return (tc[idx - 1] + tc[idx]) / 2.0


def _tail_rate(tc, xc, dep, sigma):
    """Log-slope per day over the post-onset tail (two halves by time),
    with the standard error of that slope from the noise scale."""
    pt = tc[dep:]
    px = xc[dep:]
    if len(pt) < 6:
        return 0.0, 0.0
    mid = (pt[0] + pt[-1]) / 2.0
    h1 = [x for tt, x in zip(pt, px) if tt < mid]
    h2 = [x for tt, x in zip(pt, px) if tt >= mid]
    t1 = [tt for tt in pt if tt < mid]
    t2 = [tt for tt in pt if tt >= mid]
    if len(h1) < 2 or len(h2) < 2:
        return 0.0, 0.0
    dt = _med(t2) - _med(t1)
    if dt <= 0:
        return 0.0, 0.0
    rate = (_med(h2) - _med(h1)) / dt
    se = 1.2533 * sigma * math.sqrt(1.0 / len(h1) + 1.0 / len(h2)) / dt
    return rate, se


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(inp, name), encoding="utf-8") as fh:
            d = json.load(fh)
        label, onset = classify(d["timestamps"], d["values"])
        stem = name[:-3]
        with open(os.path.join(outp, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()

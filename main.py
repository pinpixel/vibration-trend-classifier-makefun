"""Vibration trend classification and onset estimation.

Reads a JSON line {"timestamps": [...], "values": [...]} from each .in file in
MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...} to the matching
.out file in MAKEFUN_OUTPUT_DIR.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Pure Python standard library, deterministic.
"""

import json
import math
import os
import sys
from bisect import insort

LOG = math.log

# --- tunables -------------------------------------------------------------
CHANGE_LOG = LOG(1.16)      # minimum relative shift that counts as a change
TH_CAP = LOG(1.45)          # noise-based threshold never exceeds this
SEG_FRAC = 0.7              # hysteresis: segment extent vs core threshold
RISE_FRAC = 0.30            # post-onset growth share that makes a rise
CROSS_FRAC = 0.15           # onset crossing fraction for a gradual rise


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def rolling_median(xs, w):
    """Centered rolling median with window w (odd)."""
    n = len(xs)
    if n == 0:
        return []
    h = w // 2
    win = []
    out = [0.0] * n
    for j in range(min(n, h + 1)):
        insort(win, xs[j])
    for i in range(n):
        if i > 0:
            if i - h - 1 >= 0:
                rem = xs[i - h - 1]
                win.pop(win.index(rem))
            if i + h < n:
                insort(win, xs[i + h])
        m = len(win)
        out[i] = win[m // 2] if m % 2 else 0.5 * (win[m // 2 - 1] + win[m // 2])
    return out


def split_floor(t, v):
    """Separate low inactive (floor) readings from active readings.

    Floor readings form a low cluster cut off from the active values by a
    clear multiplicative gap below half the overall median.
    Returns (active_t, active_v).
    """
    n = len(v)
    if n == 0:
        return [], []
    sv = sorted(v)
    med = sv[n // 2] if n % 2 else 0.5 * (sv[n // 2 - 1] + sv[n // 2])
    best_i = -1
    best_ratio = 1.45
    for i in range(n - 1):
        if sv[i] <= 0:
            continue
        if sv[i] < 0.5 * med:
            r = sv[i + 1] / sv[i]
            if r >= best_ratio:
                best_ratio = r
                best_i = i
    if best_i < 1:  # need at least two floor readings, else it is a glitch
        return list(t), list(v)
    thr = sv[best_i]
    at = []
    av = []
    for ti, vi in zip(t, v):
        if vi > thr:
            at.append(ti)
            av.append(vi)
    if len(at) < 4:  # do not gut the series on a bad split
        return list(t), list(v)
    return at, av


def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    at, av = split_floor(t, v)
    m = len(av)
    # Rule A: fewer than 15 active readings.
    if m < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    lv = [LOG(x) for x in av]
    roll = rolling_median(lv, 7)
    glitches = set()
    for i, (x, r) in enumerate(zip(av, roll)):
        e = math.exp(r)
        if e > 0 and (x / e > 2.5 or e / x > 2.5):
            glitches.add(i)

    # --- bin the active series (equal-count bins) for segment statistics ---
    bsize = max(1, m // 200)
    bins = []  # (t_med, log_med, first_idx, last_idx)
    i = 0
    while i < m:
        j = min(m, i + bsize)
        bins.append((median(at[i:j]), median(lv[i:j]), i, j - 1))
        i = j
    nb = len(bins)
    bl = [b[1] for b in bins]

    broll = rolling_median(bl, 5)
    sigma = 1.4826 * median([abs(a - b) for a, b in zip(bl, broll)])
    th = max(CHANGE_LOG, min(3.5 * sigma, TH_CAP))
    seg_th = th * SEG_FRAC

    q = max(2, nb // 4)
    base = median(bl[:q])
    end_level = median(bl[-q:])

    # --- elevated runs on bins, bridging dips of up to 3 bins ---------------
    mask = [x - base > seg_th for x in bl]
    bridged = list(mask)
    j = 0
    while j < nb:
        if not bridged[j]:
            k = j
            while k < nb and not bridged[k]:
                k += 1
            if j > 0 and k < nb and k - j <= 3:
                for u in range(j, k):
                    bridged[u] = True
            j = k
        else:
            j += 1
    runs = []  # (first_bin, last_bin); a run needs a real core: its peak and
    # its median both clear the change threshold, so a brief noise cluster
    # riding on the segment threshold does not form a run
    j = 0
    while j < nb:
        if bridged[j]:
            k = j
            while k + 1 < nb and bridged[k + 1]:
                k += 1
            if (max(bl[j:k + 1]) - base > th
                    and median(bl[j:k + 1]) - base > th * 0.85):
                runs.append((j, k))
            j = k + 1
        else:
            j += 1

    def run_stats(run):
        a, b = run
        oi = bins[a][2]
        peak = max(bl[a:b + 1]) - base
        return oi, peak

    def confirmable(oi):
        pre_c = oi
        pre_s = (at[oi - 1] - at[0]) if oi > 0 else 0.0
        post_c = m - oi
        post_s = at[-1] - at[oi]
        return pre_c, pre_s, post_c, post_s

    def cusum_onset(oi):
        """Localise a sharp onset near index oi by two-median contrast."""
        w = 10
        lo = max(1, oi - 45)
        hi = min(m - 1, oi + 12)
        best_s = oi
        best_c = -1e18
        for s in range(lo, hi + 1):
            pre = lv[max(0, s - w):s]
            post = lv[s:s + w]
            if len(pre) < 3 or len(post) < 3:
                continue
            c = median(post) - median(pre)
            if c > best_c:
                best_c = c
                best_s = s
        if best_s <= 0:
            return at[0]
        return 0.5 * (at[best_s - 1] + at[best_s])

    def crossing_onset(oi, shift):
        """Localise a gradual rise's onset: first local median past a small
        fraction of the total shift."""
        cross = base + CROSS_FRAC * shift
        lo = max(0, oi - 20)
        hi = min(m - 1, oi + 10)
        for i in range(lo, hi + 1):
            # sustained crossing: two consecutive local windows past cross
            if (median(lv[i:i + 5]) > cross
                    and median(lv[i + 5:i + 10]) > cross):
                if i == 0:
                    return at[0]
                return 0.5 * (at[i - 1] + at[i])
        return cusum_onset(oi)

    def persistent_label(oi, peak):
        """Rise vs step for a confirmed change starting at index oi."""
        run_bin = next(a for a, b in runs if bins[a][2] == oi) if any(
            bins[a][2] == oi for a, b in runs) else 0
        post_bins = bl[run_bin:]
        shift = end_level - base
        if shift <= th:
            shift = peak
        half = len(post_bins) // 2
        if half >= 1 and len(post_bins) - half >= 1:
            m1 = median(post_bins[:half])
            m2 = median(post_bins[half:])
        else:
            m1 = m2 = end_level
        if m2 - m1 > RISE_FRAC * shift:
            return "sustained_rise", crossing_onset(oi, shift)
        return "step_stable", cusum_onset(oi)

    def rule_c(oi, peak):
        """Tail departure that cannot be confirmed: rule C and its exceptions,
        plus the ambiguous zone between C and confirmation."""
        elev_tail = sum(1 for i in range(oi, m) if i not in glitches)
        if elev_tail <= 1:
            return "no_change", None
        # Return to an earlier high regime does not trigger C.
        run_bin = next((a for a, b in runs if bins[a][2] == oi), None)
        if run_bin is not None and run_bin > 0:
            earlier_high = max(bl[:run_bin]) - base
            if earlier_high > peak - 0.1 * peak:
                return "no_change", None
        # A decaying restart transient after a long gap does not trigger C.
        if oi > 0:
            gap_before = at[oi] - at[oi - 1]
            tail = av[oi:]
            if (gap_before >= 7.0 and len(tail) >= 2
                    and tail[-1] < tail[0] * math.exp(-0.3 * peak)):
                return "no_change", None
        if elev_tail <= 5:
            mid = 0.5 * (at[oi - 1] + at[oi]) if oi > 0 else at[oi]
            if at[-1] - mid < 7.0:
                return "insufficient_data", None
        return "insufficient_data", None

    if not runs:
        return "no_change", None

    def run_peak(run):
        return max(bl[run[0]:run[1] + 1]) - base

    def run_nread(run):
        return bins[run[1]][3] - bins[run[0]][2] + 1

    def recurring(run, pk):
        """Another disjoint, multi-day run reaching a similar level: the
        level is a recurring operating level, not a one-off change."""
        for other in runs:
            if other is run:
                continue
            o_span = at[bins[other[1]][3]] - at[bins[other[0]][2]]
            if (run_nread(other) >= 3 and o_span >= 3.0
                    and run_peak(other) >= pk - 0.3):
                return True
        return False

    # The last run counts as the tail run when it reaches the final bin, or
    # stops a bin or two short while the end level itself is clearly up
    # (a noisy plateau can dip below the segment threshold at the very end).
    tail_run = None
    if runs[-1][1] == nb - 1 or (nb - 1 - runs[-1][1] <= 2 and end_level - base > th):
        tail_run = runs[-1]
    middle_runs = [r for r in runs if r is not tail_run]

    # (a) A confirmable persistent change at the tail wins, unless the tail
    # level is one the series already visited and left (a recurring level).
    if tail_run is not None:
        oi, peak = run_stats(tail_run)
        pre_c, pre_s, post_c, post_s = confirmable(oi)
        if (post_c >= 7 and post_s >= 14.0 and pre_c >= 6 and pre_s >= 10.0
                and not recurring(tail_run, peak)):
            return persistent_label(oi, peak)

    # (b) A confirmable spike among the middle runs.  Unconfirmable middle
    # runs are remembered, not acted on yet: a brief bump can be a temporary
    # effect in a series whose real change comes later.
    unconfirmed_middle = []
    for run in middle_runs:
        oi, peak = run_stats(run)
        if recurring(run, peak):
            continue
        pre_c, pre_s, post_c, post_s = confirmable(oi)
        after = bl[run[1] + 1:]
        if not after:
            continue
        recovers = median(after) - base < seg_th
        run_readings = bins[run[1]][3] - bins[run[0]][2] + 1
        run_span = at[bins[run[1]][3]] - at[oi]
        if (recovers and run_readings >= 3 and run_span >= 1.0
                and pre_c >= 6 and pre_s >= 10.0
                and post_c >= 7 and post_s >= 14.0):
            return "spike_recovery", cusum_onset(oi)
        if recovers and run_readings >= 3 and run_span >= 1.0:
            unconfirmed_middle.append(run)

    # (c) An unconfirmed tail departure: rule C.
    if tail_run is not None:
        oi, peak = run_stats(tail_run)
        return rule_c(oi, peak)

    # (d) Middle runs that are neither confirmable spikes nor noise.
    for run in middle_runs:
        oi, peak = run_stats(run)
        run_readings = bins[run[1]][3] - bins[run[0]][2] + 1
        run_span = at[bins[run[1]][3]] - at[oi]
        if run_readings >= 3 and run_span >= 1.0:
            after = bl[run[1] + 1:]
            if after and median(after) - base >= seg_th:
                # No recovery: the level stayed up in a later run's hands;
                # treat as a persistent change from here.
                pre_c, pre_s, post_c, post_s = confirmable(oi)
                if post_c >= 7 and post_s >= 14.0 and pre_c >= 6 and pre_s >= 10.0:
                    return persistent_label(oi, peak)

    # (e) A substantial middle elevation that recovered but could not be
    # confirmed leaves the series unjudgeable; a brief one is a temporary
    # effect and the series is unchanged.
    for run in unconfirmed_middle:
        oi, peak = run_stats(run)
        run_readings = bins[run[1]][3] - bins[run[0]][2] + 1
        run_span = at[bins[run[1]][3]] - at[oi]
        if run_readings >= 5 and run_span >= 2.0:
            return "insufficient_data", None

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    for name in names:
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.readline())
        t = [float(x) for x in data["timestamps"]]
        v = [float(x) for x in data["values"]]
        label, onset = classify(t, v)
        ans = {"label": label, "onset_time": onset}
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(ans) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

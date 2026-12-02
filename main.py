"""Vibration Trend Classification and Onset Estimation.

Reads a JSON line {"timestamps": [...], "values": [...]} from each .in file in
MAKEFUN_INPUT_DIR and writes {"label": ..., "onset_time": ...} to the matching
.out file in MAKEFUN_OUTPUT_DIR.

Method (all in log space, robust statistics throughout):
  1. Split the series into level blocks; blocks sitting far below both of
     their neighbours are the inactive "floor" level and are excluded.
  2. Apply the brief's insufficient-data rules A and B on the active readings
     (glitches during active periods still count as active readings).
  3. Mark isolated glitches and exclude them from shape analysis.
  4. Scan for a sustained upward change (CUSUM-style z score from prefix
     sums, validated by the post segment's median), enforce the brief's
     confirmation counts/spans, and classify the post-onset shape as step
     or sustained rise; a dedicated second scan catches spikes, whose
     elevation a mean-based scan dilutes. Onset comes from a walk-back to
     the last at-level reading before the departure.
  5. If no confirmed change exists, check the rule-C tail departure;
     otherwise the series is no_change.
"""

import json
import math
import os

LN2 = math.log(2.0)


def median(xs):
    s = sorted(xs)
    m = len(s)
    if m == 0:
        return 0.0
    if m % 2:
        return s[m // 2]
    return 0.5 * (s[m // 2 - 1] + s[m // 2])


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


# ---------------------------------------------------------------- floor split

def level_blocks(y):
    """Greedy blocks of similar log-level. Returns [(start, end, median)]."""
    blocks = []
    n = len(y)
    i = 0
    while i < n:
        j = i + 1
        med = y[i]
        while j < n:
            if abs(y[j] - med) > 0.45:
                break
            j += 1
            if (j - i) % 32 == 0 and (j - i) <= 256:
                med = median(y[i:j])
        blocks.append((i, j, median(y[i:j])))
        i = j
    return blocks


def level_groups(y):
    """Chain consecutive blocks into level groups by single linkage: a block
    joins the current group while its median steps at most 0.55 from the
    previous block's median, so a noisy floor (or a gradual rise) forms one
    group while a genuine level jump starts a new one."""
    groups = []  # [start, end, median]
    prev_med = None
    for a, b, med in level_blocks(y):
        if groups and abs(med - prev_med) <= 0.55:
            groups[-1][1] = b
        else:
            groups.append([a, b, med])
        prev_med = med
    for g in groups:
        g[2] = median(y[g[0]:g[1]])
    return groups


def floor_mask(t, y):
    """True where a reading belongs to the inactive floor level.

    Two signatures, both in log space:
      F1 (recurrence): the lowest level band (group medians within 0.75 of
         the minimum group median) recurs in at least two groups and sits
         at least 1.15 below the reference level.
      F2 (dip): a single group at least 1.15 below the nearest clearly
         higher groups on both sides; at a series edge the bar is 1.6, so
         a genuine large opening plateau is not mistaken for the floor.

    The reference level is the count-weighted dominant group median --
    except when the low band itself holds the majority of readings (a
    long inactive stretch can outnumber the active ones), in which case
    the dominant level of the groups above the band is the reference.
    """
    n = len(y)
    groups = level_groups(y)
    if len(groups) <= 1:
        return [False] * n
    mask = [False] * n

    def mark(gi):
        a, b, _ = groups[gi]
        for i in range(a, b):
            mask[i] = True

    def weighted_median(gs):
        pairs = sorted((g[2], g[1] - g[0]) for g in gs)
        total = sum(c for _, c in pairs)
        acc = 0
        for med, c in pairs:
            acc += c
            if acc >= total / 2.0:
                return med
        return pairs[-1][0]

    band_lo = min(g[2] for g in groups)
    band = [gi for gi, g in enumerate(groups) if g[2] <= band_lo + 0.75]
    band_set = set(band)
    above = [g for gi, g in enumerate(groups) if gi not in band_set]
    band_n = sum(groups[gi][1] - groups[gi][0] for gi in band)
    if above and band_n > n / 2.0:
        ref = weighted_median(above)
    else:
        ref = weighted_median(groups)

    if len(band) >= 2 and above:
        band_vals = []
        for gi in band:
            band_vals.extend(y[groups[gi][0]:groups[gi][1]])
        if median(band_vals) < ref - 1.15:
            for gi in band:
                mark(gi)

    for gi, (a, b, med) in enumerate(groups):
        if mask[a]:
            continue
        # nearest clearly higher group on each side (same-band neighbours
        # must not shield a low group from the dip test)
        neigh = []
        for step in (-1, 1):
            gj = gi + step
            hops = 0
            while 0 <= gj < len(groups) and hops < 3:
                if groups[gj][2] > med + 0.75:
                    neigh.append(groups[gj][2])
                    break
                gj += step
                hops += 1
        if len(neigh) == 2 and all(med < nb - 1.15 for nb in neigh):
            mark(gi)
        elif len(neigh) == 1 and med < neigh[0] - 1.6 and med < ref - 1.6:
            mark(gi)

    if all(mask):  # pathological: never exclude everything
        return [False] * n
    return mask


# ------------------------------------------------------------------- glitches

def glitch_mask(y):
    """Isolated one-reading excursions on the (active) series, in log space."""
    m = len(y)
    g = [False] * m
    for i in range(m):
        if 0 < i < m - 1:
            ref = 0.5 * (y[i - 1] + y[i + 1])
            if abs(y[i] - ref) > 1.1 and abs(y[i + 1] - y[i - 1]) < 0.5:
                g[i] = True
        elif m >= 3:
            ref = median(y[1:3]) if i == 0 else median(y[m - 3:m - 1])
            if abs(y[i] - ref) > 1.1:
                g[i] = True
    return g


def smooth(y, half=3):
    """Centred rolling median, index window."""
    m = len(y)
    out = []
    for i in range(m):
        out.append(median(y[max(0, i - half):i + half + 1]))
    return out


# ------------------------------------------------------------------ main logic

def classify(t, v):
    n = len(t)
    y = [math.log(max(vi, 1e-12)) for vi in v]

    fm = floor_mask(t, y)
    act = [i for i in range(n) if not fm[i]]
    if len(act) < 15:  # rule A (active readings, glitches included)
        return "insufficient_data", None
    ta_full = [t[i] for i in act]
    if ta_full[-1] - ta_full[0] < 14.0:  # rule B
        return "insufficient_data", None

    ya = [y[i] for i in act]
    gm = glitch_mask(ya)
    keep = [k for k in range(len(act)) if not gm[k]]
    tg = [ta_full[k] for k in keep]
    yg = [ya[k] for k in keep]
    m = len(yg)
    if m < 13:
        return "no_change", None

    ys = smooth(yg)
    # noise scale from successive differences
    diffs = [abs(yg[i + 1] - yg[i]) for i in range(m - 1)]
    s = max(0.015, min(0.35, 1.4826 * median(diffs) / math.sqrt(2.0)))
    # a time gap wider than this is a sampling break: never walk an onset
    # estimate across one (the gap midpoint is the estimate there)
    spacings = [tg[i + 1] - tg[i] for i in range(m - 1)]
    gap_limit = max(2.5, 5.0 * median(spacings))

    # prefix sums for O(1) segment statistics
    P = [0.0] * (m + 1)
    PT = [0.0] * (m + 1)
    for i in range(m):
        P[i + 1] = P[i] + yg[i]
        PT[i + 1] = PT[i] + tg[i] * yg[i]

    def seg_mean(a, b):
        return (P[b] - P[a]) / (b - a)

    best = None  # (z, k, mu0, mu1)
    for k in range(6, m - 6):
        if tg[k - 1] - tg[0] < 10.0:
            continue
        if tg[-1] - tg[k] < 14.0:
            break
        mu0 = seg_mean(0, k)
        mu1 = seg_mean(k, m)
        e = mu1 - mu0
        if e <= 0:
            continue
        z = e / (s * math.sqrt(1.0 / k + 1.0 / (m - k)))
        if best is None or z > best[0]:
            best = (z, k, mu0, mu1)

    delta = max(0.07, 1.5 * s)

    def find_crossing(mu0, near_k):
        """First index near near_k whose smoothed level departs upward."""
        lo = max(5, near_k - 25)
        hi = min(m - 3, near_k + 6)
        for j in range(lo, hi):
            if ys[j] > mu0 + delta and ys[j + 1] > mu0 + delta * 0.5 \
                    and ys[j + 2] > mu0 + delta * 0.5:
                return j
        return near_k

    def onset_walkback(mu0, j_cross, dep):
        """Onset time: walk back from the crossing to the last reading still
        at the old level; the onset is the midpoint into the first departed
        reading (which also lands inside a sampling gap for gap steps).
        Two consecutive departed readings are required to keep walking, so
        a lone noisy reading at the old level cannot drag the onset back.
        The departure threshold scales with the total departure (dep): the
        pre-onset segment often sits on operating levels slightly above the
        global pre mean, and only a threshold that is a fair fraction of
        the real departure stops the walk at the true knee."""
        d0 = max(0.035, 0.55 * s, 0.16 * dep)
        j = j_cross
        while j - 2 >= 5 and ys[j - 1] > mu0 + d0 and ys[j - 2] > mu0 + d0 \
                and tg[j] - tg[j - 1] <= gap_limit:
            j -= 1
        if j >= 1:
            return 0.5 * (tg[j - 1] + tg[j]), j
        return tg[0], j

    def spike_at(j, mu0):
        """Validate a spike starting at index j; returns (elev, block_start)
        or None. Elevation is measured on the smoothed curve within the
        next 25 days; the block must recover toward the old baseline."""
        if m - j < 7 or tg[-1] - tg[j] < 14.0:
            return None
        peak = -1e18
        i2 = j
        while i2 < m and tg[i2] - tg[j] <= 25.0:
            if ys[i2] > peak:
                peak = ys[i2]
            i2 += 1
        elev = peak - mu0
        if elev < max(0.30, 4.5 * s):
            return None
        thr = mu0 + 0.4 * elev
        # the candidate reading itself must be elevated in the raw series:
        # the centred smoothing window can pull an at-level reading that
        # sits just before a gap up over the threshold
        if yg[j] <= thr:
            return None
        last_above = j - 1
        dips = 0
        b = j
        while b < m:
            if ys[b] > thr:
                last_above = b
                dips = 0
            else:
                dips += 1
                if dips > 1:
                    break
            b += 1
        if last_above - j + 1 < 2:
            return None
        if last_above - j + 1 < 3 and elev < 0.35:
            return None  # a marginal elevation needs a wider block
        rec_thr = mu0 + 0.45 * elev
        rec = sum(1 for i3 in range(last_above + 1, m) if ys[i3] <= rec_thr)
        if rec < 3:
            return None
        tail_n = max(3, m // 8)
        tail = mean(yg[m - tail_n:])
        if tail - mu0 > min(0.35, 0.5 * elev):
            return None
        # the block's true start: extend back over consecutive elevated
        # readings (never across a sampling gap)
        block_start = j
        while block_start - 1 >= 6 and ys[block_start - 1] > thr \
                and tg[block_start] - tg[block_start - 1] <= gap_limit:
            block_start -= 1
        # restart transient: a brief, peak-first decay right after a long
        # inactive gap is an artefact, not a spike
        gap_before = tg[block_start] - tg[block_start - 1] \
            if block_start >= 1 else 0.0
        block_span = tg[last_above] - tg[block_start]
        if gap_before > 8.0 and block_span < 4.0 \
                and ys[block_start] >= peak - 0.05:
            return None
        return elev, block_start

    # ---- scan 1: sustained change (step or rise) via the CUSUM z score,
    # validated by the post segment's median (a few loud tail readings can
    # lift a mean, but they cannot lift a median).
    if best is not None:
        z, k, mu0, mu1 = best
        e = mu1 - mu0
        if e >= 0.15 and z >= 5.5:
            j = find_crossing(mu0, k)
            med_post = median(yg[k:])
            peak_elev = max(ys[j:]) - mu0
            if med_post - mu0 >= 0.12:
                # post-onset thirds of the smoothed curve: a spike descends
                # from its peak toward the old level (it may recover only
                # mostly, which still lifts the post median); a step (even
                # a ramped one) reaches its plateau and stays; a sustained
                # rise is still climbing in the last third
                seg = ys[j:]
                third = max(1, len(seg) // 3)
                l_first = median(seg[:third])
                l_mid = median(seg[third:2 * third])
                l_last = median(seg[2 * third:])
                climb_total = l_last - l_first
                climb_late = l_last - l_mid
                # peak level: median of the largest few smoothed values in
                # the first half of the post segment (a short spike fills
                # none of the thirds, but it fills this)
                half = seg[:max(3, len(seg) // 2)]
                top_n = max(3, len(seg) // 8)
                peak_level = median(sorted(half)[-top_n:])
                if peak_elev >= 0.30 and \
                        peak_level - l_last >= max(0.15, 0.35 * peak_elev) and \
                        l_last - mu0 <= 0.55 * peak_elev:
                    onset, _jj = onset_walkback(mu0, j, peak_elev)
                    return "spike_recovery", onset
                onset, _jj = onset_walkback(mu0, j, max(0.0, l_last - mu0))
                if climb_total >= 0.18 and \
                        climb_late >= max(0.10, 0.20 * climb_total):
                    return "sustained_rise", onset
                return "step_stable", onset

    # ---- scan 2: a dedicated spike scan (the mean-based scan dilutes a
    # spike, whose elevation occupies only part of the post-onset group).
    spike_best = None
    for j in range(6, m - 2):
        if tg[j - 1] - tg[0] < 10.0:
            continue
        if tg[-1] - tg[j] < 14.0:
            break
        mu0 = seg_mean(0, j)
        if yg[j] <= mu0 + 0.15 and ys[j] <= mu0 + 0.15:
            continue  # a spike block cannot start at an at-level reading
        got = spike_at(j, mu0)
        if got is not None and (spike_best is None or got[0] > spike_best[0]):
            spike_best = (got[0], got[1], mu0)
    if spike_best is not None:
        elev, j, mu0 = spike_best
        onset, _jj = onset_walkback(mu0, j, elev)
        return "spike_recovery", onset
    # rule C: clear upward departure only at the very end, 2-5 elevated readings
    mu_pre = median(ys[:max(6, m // 2)])
    thr = mu_pre + max(0.15, 3.0 * s)
    suf = 0
    for i in range(m - 1, -1, -1):
        if ys[i] > thr:
            suf += 1
        else:
            break
    if 2 <= suf <= 5 and m - suf >= 6:
        first_elev = tg[m - suf]
        last_pre = tg[m - suf - 1]
        c_measure = ta_full[-1] - 0.5 * (last_pre + first_elev)
        if c_measure < 7.0:
            return "insufficient_data", None

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.readline())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()

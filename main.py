"""Vibration trend classification and onset estimation.

Log-amplitude series are cleaned of inactive floor readings and
glitches, summarised by a windowed upper-quantile baseline, and
classified by penalised change-point fits (step / ramp / rise /
two-slope rise / spike) with explicit insufficient-data rules.
"""

import json
import math
import os


def qtl(sv, q):
    n = len(sv)
    if n == 1:
        return sv[0]
    p = q * (n - 1)
    lo = int(p)
    hi = min(lo + 1, n - 1)
    return sv[lo] * (1 - (p - lo)) + sv[hi] * (p - lo)


def med(v):
    return qtl(sorted(v), 0.5)


def mad(seg):
    if len(seg) < 3:
        return 0.0
    c = med(seg)
    return 1.4826 * med([abs(x - c) for x in seg])


def split_floor(ts, ys):
    """Active mask: drop a low inactive floor cluster if one exists.

    The floor is the largest gap in sorted log-amplitude; a clean
    abrupt step can mimic it, so the split is rejected when both
    sides look like stable, time-separated active plateaus.
    """
    n = len(ys)
    order = sorted(range(n), key=lambda i: ys[i])
    gap, gj = 0.0, -1
    for j in range(n - 1):
        g = ys[order[j + 1]] - ys[order[j]]
        if g > gap:
            gap, gj = g, j
    act = [True] * n
    if gj < 0 or gap <= 1.0:
        return act
    lo_i, hi_i = order[:gj + 1], order[gj + 1:]
    if len(hi_i) < 4:
        return act
    lo_t = [ts[i] for i in lo_i]
    hi_t = [ts[i] for i in hi_i]
    lo_y = sorted(ys[i] for i in lo_i)
    hi_y = sorted(ys[i] for i in hi_i)
    step_like = (
        gap < 1.8
        and max(lo_t) < min(hi_t)
        and qtl(lo_y, 0.9) - qtl(lo_y, 0.1) < 0.55
        and qtl(hi_y, 0.9) - qtl(hi_y, 0.1) < 0.55
        and len(lo_i) >= 15 and max(lo_t) - min(lo_t) >= 14.0
        and len(hi_i) >= 7 and max(hi_t) - min(hi_t) >= 14.0
    )
    if step_like:
        return act
    for i in lo_i:
        act[i] = False
    return act


def flag_glitches(ay):
    m = len(ay)
    out = [False] * m
    for i in range(m):
        nb = [ay[j] for j in (i - 2, i - 1, i + 1, i + 2) if 0 <= j < m]
        if len(nb) >= 2 and abs(ay[i] - med(nb)) > 0.85 and max(nb) - min(nb) < 0.7:
            out[i] = True
    return out


def build_bins(at, ay, keep):
    """Windowed 80th-percentile baseline on a regular time grid."""
    t0 = at[0]
    span = at[-1] - t0
    w = max(max(0.5, min(2.0, span / 90.0)), span / 400.0)
    buckets = {}
    for t, y, k in zip(at, ay, keep):
        if k:
            buckets.setdefault(int((t - t0) / w), []).append(y)
    for b in buckets:
        buckets[b].sort()
    reach = max(1, int(math.ceil(max(2.5, 2.2 * w) / w)))
    bt, by = [], []
    for b in sorted(buckets):
        pool = []
        for nb in range(b - reach, b + reach + 1):
            if nb in buckets:
                pool.extend(buckets[nb])
        pool.sort()
        bt.append(t0 + (b + 0.5) * w)
        by.append(qtl(pool, 0.8))
    if len(by) >= 5:  # running median of five kills short dips/bumps
        by = [med(by[max(0, i - 2):min(len(by), i + 3)]) for i in range(len(by))]
    return bt, by


class P:
    """Prefix sums: O(1) segment SSE for constant / linear fits."""

    def __init__(self, xs, ys):
        self.n = len(ys)
        self.sx = [0.0]
        self.sxx = [0.0]
        self.sy = [0.0]
        self.syy = [0.0]
        self.sxy = [0.0]
        for x, y in zip(xs, ys):
            self.sx.append(self.sx[-1] + x)
            self.sxx.append(self.sxx[-1] + x * x)
            self.sy.append(self.sy[-1] + y)
            self.syy.append(self.syy[-1] + y * y)
            self.sxy.append(self.sxy[-1] + x * y)

    def cs(self, a, b):
        c = b - a
        if c <= 0:
            return 0.0
        sy = self.sy[b] - self.sy[a]
        return self.syy[b] - self.syy[a] - sy * sy / c

    def mn(self, a, b):
        return (self.sy[b] - self.sy[a]) / (b - a)

    def lp(self, a, b):
        c = b - a
        if c < 2:
            return 0.0, (self.mn(a, b) if c == 1 else 0.0)
        sx = self.sx[b] - self.sx[a]
        sxx = self.sxx[b] - self.sxx[a]
        sy = self.sy[b] - self.sy[a]
        sxy = self.sxy[b] - self.sxy[a]
        den = c * sxx - sx * sx
        if den <= 1e-12:
            return 0.0, sy / c
        sl = (c * sxy - sx * sy) / den
        return sl, (sy - sl * sx) / c

    def ls(self, a, b):
        c = b - a
        if c < 2:
            return 0.0
        sl, ic = self.lp(a, b)
        sx = self.sx[b] - self.sx[a]
        sxx = self.sxx[b] - self.sxx[a]
        sy = self.sy[b] - self.sy[a]
        syy = self.syy[b] - self.syy[a]
        sxy = self.sxy[b] - self.sxy[a]
        sse = syy - 2 * sl * sxy - 2 * ic * sy + sl * sl * sxx + 2 * sl * ic * sx + c * ic * ic
        return max(sse, 0.0)

    def sl(self, a, b):
        return self.lp(a, b)[0]


def cont_rise(pf, bt, k):
    """Flat-then-linear fit continuous at bin k: (sse, slope)."""
    nb, tk = pf.n, bt[k]
    n2 = nb - k
    sy, syy = pf.sy[nb], pf.syy[nb]
    sx2 = pf.sx[nb] - pf.sx[k]
    sxx2 = pf.sxx[nb] - pf.sxx[k]
    sy2 = pf.sy[nb] - pf.sy[k]
    sxy2 = pf.sxy[nb] - pf.sxy[k]
    su = sx2 - n2 * tk
    suu = sxx2 - 2 * tk * sx2 + n2 * tk * tk
    suy = sxy2 - tk * sy2
    den = nb * suu - su * su
    if den <= 1e-12:
        return None, 0.0
    slope = (nb * suy - su * sy) / den
    level = (sy - slope * su) / nb
    return max(syy - level * sy - slope * suy, 0.0), slope


def two_slope(pf, bt, k1, k2):
    """Continuous flat -> slope s1 -> slope s1+ds fit: (sse, s1, ds)."""
    nb, t1, t2 = pf.n, bt[k1], bt[k2]
    sy, syy = pf.sy[nb], pf.syy[nb]

    def sums(k, tk):
        n = nb - k
        sx = pf.sx[nb] - pf.sx[k]
        sxx = pf.sxx[nb] - pf.sxx[k]
        syv = pf.sy[nb] - pf.sy[k]
        sxy = pf.sxy[nb] - pf.sxy[k]
        return n, sx - n * tk, sxx - 2 * tk * sx + n * tk * tk, sxy - tk * syv, sx, sxx

    _, su1, su1u1, su1y, _, _ = sums(k1, t1)
    n2, su2, su2u2, su2y, sx2, sxx2 = sums(k2, t2)
    su1u2 = sxx2 - (t1 + t2) * sx2 + n2 * t1 * t2
    a = [[float(nb), su1, su2], [su1, su1u1, su1u2], [su2, su1u2, su2u2]]
    b = [sy, su1y, su2y]

    def det(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))

    d0 = det(a)
    if abs(d0) <= 1e-12:
        return None, 0.0, 0.0
    sol = []
    for col in range(3):
        m = [row[:] for row in a]
        for r in range(3):
            m[r][col] = b[r]
        sol.append(det(m) / d0)
    return max(syy - sol[0] * sy - sol[1] * su1y - sol[2] * su2y, 0.0), sol[1], sol[2]


def ramp_fit(pf, bt, by, th, pen):
    """Best constant -> ramp -> constant fit; onset is the ramp foot."""
    nb = pf.n
    width = bt[1] - bt[0] if nb > 1 else 1.0
    max_ramp = max(1, int(42.0 / max(width, 0.25)))
    best, pair = None, None
    for s1 in range(2, nb - 1):
        pre = med(by[:s1])
        head = pf.cs(0, s1)
        for s2 in range(s1, min(nb - 1, s1 + max_ramp) + 1):
            plateau = pf.mn(s2, nb)
            delta = plateau - pre
            if delta < th or (s2 > s1 + 1 and pf.sl(s1, s2) <= 0):
                continue
            if s2 > s1:  # ramp must connect baseline to plateau
                sl, ic = pf.lp(s1, s2)
                tol = 0.6 * th + 0.2 * delta
                if abs(sl * bt[s1] + ic - pre) > tol or abs(sl * bt[s2 - 1] + ic - plateau) > tol:
                    continue
            sse = head + pf.ls(s1, s2) + pf.cs(s2, nb)
            if best is None or sse < best:
                best, pair = sse, (s1, s2)
    if pair is not None:  # earliest foot that still fits and climbs
        s1, s2 = pair
        for cand in range(max(2, s1 - 14), s1):
            if s2 > cand + 1 and pf.sl(cand, s2) <= 0:
                continue
            delta = pf.mn(s2, nb) - med(by[:cand])
            climb = pf.sl(cand, s2) * (bt[s2] - bt[cand]) if s2 > cand else delta
            if climb < 0.6 * delta:
                continue
            if pf.cs(0, cand) + pf.ls(cand, s2) + pf.cs(s2, nb) <= best + 0.5 * pen:
                pair = (cand, s2)
                break
    return best, pair


def end_level_of(bt, by):
    """Final regime level: low quantile of the last quarter of time."""
    tail = [y for t, y in zip(bt, by) if t >= bt[-1] - 0.25 * (bt[-1] - bt[0])]
    return qtl(sorted(tail if len(tail) >= 3 else by[-5:]), 0.35)


def shape_label(pf, bt, by, k, th):
    nb = pf.n
    pre, end, peak = med(by[:k]), end_level_of(bt, by), max(by[k:])
    ta = k + int(0.6 * (nb - k))
    tail_rise = pf.sl(ta, nb) * (bt[-1] - bt[ta])
    if peak - pre >= th and end - pre < 0.45 * (peak - pre):
        return "spike_recovery"
    if end - pre >= th and tail_rise >= 0.5 * th:
        return "sustained_rise"
    if end - pre >= th:
        return "step_stable"
    if peak - pre >= th:
        return "spike_recovery"
    return None


def refine_onset(at, ay, keep, ct, rise):
    """Reading-level split within a few days of a bin onset."""
    idx = [i for i in range(len(at)) if keep[i]]
    if len(idx) < 4:
        return ct, 0
    hw = 4.5 if rise else 6.0
    pos = [j for j, i in enumerate(idx) if abs(at[i] - ct) <= hw]
    if pos:
        j0, j1 = pos[0], pos[-1] + 1
    else:
        j0 = min(range(len(idx)), key=lambda j: abs(at[idx[j]] - ct))
        j1 = j0 + 1
    while j0 > 0 and sum(1 for j in range(j0, j1) if at[idx[j]] < ct) < 3:
        j0 -= 1
    while j1 < len(idx) and sum(1 for j in range(j0, j1) if at[idx[j]] >= ct) < 3:
        j1 += 1
    win = idx[j0:j1] if j1 - j0 >= 4 else idx
    xs = [at[i] for i in win]
    pf = P(xs, [ay[i] for i in win])
    lo = 2 if len(win) >= 6 else 1
    hi = len(win) - 2 if len(win) >= 6 else len(win) - 1
    bs, be = lo, None
    for s in range(lo, hi + 1):
        if rise:
            sse, slope = cont_rise(pf, xs, s)
            if sse is None or slope <= 0:
                continue
        else:
            sse = pf.cs(0, s) + pf.cs(s, len(win))
        if be is None or sse < be:
            be, bs = sse, s
    return 0.5 * (xs[bs - 1] + xs[bs]), win[bs]


def find_change(pf, bt, by, th, pen):
    """Best penalised change model: (label, onset bin, aux, sse gain)."""
    nb = pf.n
    if nb < 5:
        return None
    sse0 = pf.cs(0, nb)
    end_level = end_level_of(bt, by)
    kmin = 2
    while kmin < nb - 2 and bt[kmin] - bt[0] < 9.0:
        kmin += 1
    cache = {}

    def req(k):
        if k not in cache:
            cache[k] = max(th, 3.4 * mad(by[:k]))
        return cache[k]

    cand = []
    step_k, step_sse = None, None
    for k in range(kmin, nb - 1):
        if med(by[k:]) - med(by[:k]) < max(req(k), 2.0 * mad(by[k:])):
            continue
        s = pf.cs(0, k) + pf.cs(k, nb)
        if step_sse is None or s < step_sse:
            step_sse, step_k = s, k
    if step_k is not None:
        cand.append((step_sse + 3 * pen, step_sse, "step_stable", step_k, pf.mn(step_k, nb)))
    ramp_sse, ramp_pair = ramp_fit(pf, bt, by, th, pen)
    if ramp_pair is not None and ramp_pair[0] >= kmin:
        s1, s2 = ramp_pair
        if pf.mn(s2, nb) - med(by[:s1]) >= max(req(s1), 2.0 * mad(by[s2:])):
            onset_k = step_k if (bt[s2] - bt[s1] < 11.0 and step_k is not None) else s1
            cand.append((ramp_sse + 5 * pen, ramp_sse, "step_stable", onset_k, pf.mn(s2, nb)))
    rise_k, rise_sse, rise_slope = None, None, 0.0
    for k in range(kmin, nb - 1):
        sse, slope = cont_rise(pf, bt, k)
        if sse is not None and slope > 0 and (rise_sse is None or sse < rise_sse):
            rise_sse, rise_k, rise_slope = sse, k, slope
    if rise_k is not None and rise_slope * (bt[-1] - bt[rise_k]) >= 0.8 * req(rise_k) \
            and end_level - med(by[:rise_k]) >= req(rise_k):
        cand.append((rise_sse + 6 * pen, rise_sse, "sustained_rise", rise_k, end_level))
    two_best, two_pair, two_sl = None, None, (0.0, 0.0)

    def scan_two(a1, b1, a2, b2, stride):
        nonlocal two_best, two_pair, two_sl
        for k1 in range(a1, b1, stride):
            if pf.mn(k1, min(k1 + 3, nb)) < med(by[:k1]) - 0.4 * th:
                continue
            for k2 in range(max(a2, k1 + 3), b2, stride):
                if bt[k2] - bt[k1] < 5.0:
                    continue
                sse, s1, ds = two_slope(pf, bt, k1, k2)
                if sse is None or s1 <= 0 or s1 + ds <= 0:
                    continue
                if two_best is None or sse < two_best:
                    two_best, two_pair, two_sl = sse, (k1, k2), (s1, ds)

    if nb > 160:
        scan_two(kmin, nb - 3, kmin + 3, nb - 1, 4)
        if two_pair is not None:
            c1, c2 = two_pair
            scan_two(max(kmin, c1 - 4), min(nb - 3, c1 + 5), max(kmin + 3, c2 - 4), min(nb - 1, c2 + 5), 1)
    else:
        scan_two(kmin, nb - 3, kmin + 3, nb - 1, 1)
    if two_pair is not None:
        k1, k2 = two_pair
        s1, ds = two_sl
        seg_rise = s1 * (bt[k2] - bt[k1])
        total = seg_rise + (s1 + ds) * (bt[-1] - bt[k2])
        gradual = True
        if k2 - k1 >= 3:
            mid_t = 0.5 * (bt[k1] + bt[k2])
            mm = min(range(k1, k2), key=lambda j: abs(bt[j] - mid_t))
            if by[mm] - (med(by[:k1]) + s1 * (bt[mm] - bt[k1])) > 0.25 * seg_rise + 0.5 * th:
                gradual = False
            if bt[k2] - bt[k1] >= 12.0:
                ta, tb = k1 + (k2 - k1) // 3, k1 + 2 * (k2 - k1) // 3
                if pf.mn(tb, k2) - pf.mn(k1, ta) < 0.45 * seg_rise:
                    gradual = False
        if gradual and total >= 0.8 * req(k1) and end_level - med(by[:k1]) >= req(k1):
            onset_k = k2 if (ds > 0 and bt[k2] - bt[k1] >= 10.0 and seg_rise < 0.6 * th) else k1
            if onset_k == k1:
                cross = min(bt[k1] + 0.35 * th / s1, bt[k1] + 6.0)
                while onset_k < k2 and bt[onset_k] < cross:
                    onset_k += 1
            cand.append((two_best + 9 * pen, two_best, "sustained_rise", onset_k, end_level))
    spike_pair, spike_sse = None, None
    for k1 in range(kmin, nb - 3):
        pre = med(by[:k1])
        pre_high = qtl(sorted(by[:k1]), 0.9)
        rq = max(req(k1), 0.29)
        for k2 in range(k1 + 1, nb - 2):
            mid = pf.mn(k1, k2)
            if mid - pre < rq or mid <= pre_high + 0.4 * th or bt[k2 - 1] - bt[k1] < 3.5:
                continue
            if pf.mn(max(0, k1 - 4), k1) - pre > 0.35 * (mid - pre):
                continue
            s = pf.cs(0, k1) + pf.cs(k1, k2) + pf.cs(k2, nb)
            if spike_sse is None or s < spike_sse:
                spike_sse, spike_pair = s, (k1, k2)
    if spike_pair is not None:
        k1, k2 = spike_pair
        mid, pre = pf.mn(k1, k2), med(by[:k1])
        ratio = (end_level - pre) / (mid - pre)
        mid_span, end_span = bt[k2 - 1] - bt[k1], bt[-1] - bt[k2]
        rec = ratio < 0.4 or (ratio < 0.55 and (end_span < 20.0 or mid_span >= 10.0)) \
            or (ratio < 0.7 and mid_span >= 10.0 and end_span < 20.0)
        if ratio > 0.4 and mid_span < 4.0:
            rec = False
        if rec:
            cand.append((spike_sse + 5 * pen, spike_sse, "spike_recovery", k1, mid))
    if not cand:
        return None
    cand.sort()
    _, raw, label, k, aux = cand[0]
    ta = k + int(0.6 * (nb - k))
    tail_rise = pf.sl(ta, nb) * (bt[-1] - bt[ta])
    if label == "sustained_rise" and tail_rise < 0.3 * th:
        label = "step_stable"
    if label == "step_stable":
        ma, mb = k + int(0.55 * (nb - k)), k + int(0.75 * (nb - k))
        if tail_rise >= 0.5 * th and end_level - pf.mn(ma, max(mb, ma + 1)) >= 0.35 * th:
            label = "sustained_rise"
    return label, k, aux, sse0 - raw


def spike_onset(at, ay, keep, ct, pre, mid):
    idx = [i for i in range(len(at)) if keep[i]]
    if len(idx) < 4 or mid <= pre:
        return refine_onset(at, ay, keep, ct, False)

    def smooth(j):
        return med([ay[idx[q]] for q in (j - 1, j, j + 1) if 0 <= q < len(idx)])

    d = mid - pre
    j = 0
    while j < len(idx) and at[idx[j]] < ct - 12.0:
        j += 1
    while j < len(idx):
        if smooth(j) > pre + 0.3 * d and (j + 1 >= len(idx) or smooth(j + 1) > pre + 0.2 * d):
            i = idx[j]
            return 0.5 * ((at[idx[j - 1]] if j > 0 else at[i]) + at[i]), i
        j += 1
    return refine_onset(at, ay, keep, ct, False)


def decayed(ay, elev, th):
    third = max(1, len(elev) // 3)
    head = med([ay[i] for i in elev[:third]])
    foot = med([ay[i] for i in elev[-third:]])
    return head, foot


def rule_c_verdict(at, ay, keep, bt, by, pre, th, post):
    """Insufficient-data vs no-change for an unconfirmed tail."""
    elev = [i for i in post if ay[i] > pre + 0.7 * th]
    if len(elev) < 2:
        return "no_change"
    fe = at[elev[0]]
    pre_t = [at[i] for i in range(len(at)) if keep[i] and at[i] < fe]
    if not pre_t:
        return "no_change"
    short = (len(elev) <= 5 and at[-1] - 0.5 * (pre_t[-1] + fe) < 7.0) or at[-1] - fe < 7.0
    if not short:
        return "no_change"
    earlier = [by[j] for j in range(len(by)) if bt[j] < fe - 5.0]
    if med([ay[i] for i in elev]) <= (max(earlier) if earlier else pre) + 0.5 * th:
        return "no_change"
    head, foot = decayed(ay, elev, th)
    if foot < head - 0.5 * th:
        return "no_change"
    if fe - pre_t[-1] >= 4.0 and foot < head - 0.25 * th:
        return "no_change"
    return "insufficient_data"


def tail_rule_c(at, ay, keep, bt, by, th):
    """Rule C when bin models found no change: short elevated tail."""
    nb = len(by)
    base = med(by[:max(2, nb - 3)])
    idx = [i for i in range(len(at)) if keep[i]]
    elev = [i for i in idx if ay[i] > base + th]
    if not (2 <= len(elev) <= 5):
        return "no_change"
    fe = at[elev[0]]
    if at[-1] - fe > 10.0:
        return "no_change"
    pre_t = [at[i] for i in idx if at[i] < fe]
    if not pre_t or at[-1] - 0.5 * (pre_t[-1] + fe) >= 7.0:
        return "no_change"
    earlier = [by[j] for j in range(nb) if bt[j] < fe - 5.0]
    if med([ay[i] for i in elev]) <= (max(earlier) if earlier else base) + 0.5 * th:
        return "no_change"
    head, foot = decayed(ay, elev, th)
    if foot < head - 0.5 * th:
        return "no_change"
    if fe - pre_t[-1] >= 4.0 and foot < head - 0.25 * th:
        return "no_change"
    return "insufficient_data"


def classify(ts, vs):
    if not ts:
        return {"label": "insufficient_data", "onset_time": None}
    ys = [math.log(max(v, 1e-12)) for v in vs]
    act = split_floor(ts, ys)
    at = [t for t, a in zip(ts, act) if a]
    ay = [y for y, a in zip(ys, act) if a]
    if len(at) < 15 or at[-1] - at[0] < 14.0:
        return {"label": "insufficient_data", "onset_time": None}
    keep = [not g for g in flag_glitches(ay)]
    bt, by = build_bins(at, ay, keep)
    nb = len(by)
    if nb < 4:
        return {"label": "no_change", "onset_time": None}
    sigma = max(0.03, 1.4826 * med([abs(by[i + 1] - by[i]) for i in range(nb - 1)]) / math.sqrt(2.0))
    th = max(0.145, 3.0 * sigma)
    pen = 6.0 * sigma * sigma
    pf = P(bt, by)
    found = find_change(pf, bt, by, th, pen)
    if found is None:
        return {"label": tail_rule_c(at, ay, keep, bt, by, th), "onset_time": None}
    label, k, aux, _ = found
    for _ in range(3):  # earliest strong persistent earlier departure
        if k < 6:
            break
        earlier = find_change(P(bt[:k], by[:k]), bt[:k], by[:k], th, pen)
        if earlier is None:
            break
        _, k_new, _, gain = earlier
        if k_new >= k or bt[k_new] - bt[0] < 8.0 or gain < 50.0 * pen:
            break
        main_delta = max(end_level_of(bt, by), max(by[k:])) - med(by[:k])
        earlier_delta = max(med(by[k - max(3, k // 8):k]), max(by[k_new:k])) - med(by[:k_new])
        if earlier_delta < max(th, 0.25 * main_delta):
            break
        relabel = shape_label(pf, bt, by, k_new, th)
        if relabel is None:
            break
        label, k = relabel, k_new
        if label == "spike_recovery":
            aux = max(by[k:])
    if label == "sustained_rise" and k >= 3:
        pre_med = med(by[:k])
        seg = by[max(0, k - 8):k]
        if max(seg) - min(seg) > th:
            j = k
            while j < nb - 2 and bt[j] - bt[k] < 25.0 and med(by[j:j + 3]) <= pre_med + 0.5 * th:
                j += 1
            k = j
    pre = med(by[:k])
    if label == "spike_recovery":
        onset, post_idx = spike_onset(at, ay, keep, bt[k], pre, aux)
    else:
        onset, post_idx = refine_onset(at, ay, keep, bt[k], label == "sustained_rise")
    post = [i for i in range(post_idx, len(at)) if keep[i]]
    if (at[-1] - at[post_idx] if post else 0.0) < 14.0 or len(post) < 7:
        return {"label": rule_c_verdict(at, ay, keep, bt, by, pre, th, post), "onset_time": None}
    return {"label": label, "onset_time": round(min(max(onset, ts[0]), ts[-1]), 4)}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as fh:
            data = json.load(fh)
        result = classify(data["timestamps"], data["values"])
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()

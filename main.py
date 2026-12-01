#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON case ({"timestamps": [...], "values": [...]}) from the .in
file in MAKEFUN_INPUT_DIR (default /input) and writes {"label": ...,
"onset_time": ...} to the matching .out file in MAKEFUN_OUTPUT_DIR
(default /output). Falls back to stdin/stdout when no .in file is present.

Method (all in log-amplitude space, robust statistics throughout):
  1. Split low inactive floor readings from active readings.
  2. Apply insufficient-data rules A (active count) and B (active span).
  3. Mark isolated glitches; drop them for shape analysis only.
  4. Drop decaying restart transients after inactive gaps.
  5. Scan for a change point with constant/step/rise/spike model fits,
     require a clear effect size, then classify the post-onset shape.
  6. Apply rule C (unconfirmed upward departure at the very end).
"""
import json
import math
import os
import sys


# ---------- small robust helpers ----------

def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    if n == 1:
        return s[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def mad_sigma(xs, center=None):
    if not xs:
        return 0.0
    c = median(xs) if center is None else center
    return 1.4826 * median([abs(x - c) for x in xs])


def huber(r, c):
    a = abs(r)
    if a <= c:
        return 0.5 * r * r
    return c * (a - 0.5 * c)


# ---------- preprocessing ----------

def split_inactive(values, times):
    """Return a boolean list: True where the reading is an inactive floor
    reading. The floor is the tight low cluster far below the active
    level (estimated from the upper quartile, so a majority-floor series
    still splits). A low cluster that forms one long prefix block with a
    confirmed active segment after it is a step's pre-baseline, not a
    floor, and is left active."""
    n = len(values)
    ref = quantile(values, 0.90)
    if ref <= 0:
        return [False] * n
    logs = sorted(math.log(max(v, 1e-9)) for v in values)
    thr_gap = None
    best_gap = 0.45
    for j in range(n - 1):
        gap = logs[j + 1] - logs[j]
        if gap < best_gap:
            continue
        if j + 1 < 3 and not (j + 1 == 2 and gap >= 2.5):
            continue  # a lone low glitch is not a floor cluster
        lower_med = math.exp(median(logs[:j + 1]))
        if lower_med >= ref / 3.2:
            continue
        if math.exp(logs[j]) >= ref / 1.7:
            continue
        # The real floor boundary is the widest valid gap; a stray low
        # glitch below the floor must not win over it.
        best_gap = gap
        thr_gap = math.exp(0.5 * (logs[j] + logs[j + 1]))
    if thr_gap is not None:
        thr = thr_gap
    else:
        # Fallback for a smeared floor boundary (no wide gap): estimate the
        # floor level from the lowest readings against the upper quartile.
        ref75 = quantile(values, 0.75)
        low = sorted(v for v in values if v < ref75 / 3.0)
        if not low:
            return [False] * n
        # The floor level comes from the bottom of the low cluster, not
        # its decile: on a rise series the low cluster also holds the
        # pre-rise baseline, whose level must not set the threshold.
        floor_level = quantile(low, 0.02)
        if floor_level <= 0:
            floor_level = low[0]
        thr = floor_level * 2.2
        if thr >= ref75 / 2.0:
            return [False] * n
    inactive = [v < thr for v in values]
    # Contiguity guard: a single prefix block of "inactive" readings with
    # baseline-like support, followed by a confirmed active segment, is a
    # step's pre-baseline.
    act = [i for i in range(n) if not inactive[i]]
    ina = [i for i in range(n) if inactive[i]]
    if act and ina and max(ina) < min(act):
        ina_span = times[ina[-1]] - times[ina[0]]
        act_span = times[act[-1]] - times[act[0]]
        if len(ina) >= 8 and ina_span >= 10.0 and len(act) >= 15 and act_span >= 14.0:
            return [False] * n
    return inactive


def mark_glitches(t, y):
    """Isolated one-reading excursions: deviates from both neighbours in the
    same direction by a wide margin."""
    n = len(y)
    g = [False] * n
    for i in range(1, n - 1):
        d1 = y[i] - y[i - 1]
        d2 = y[i] - y[i + 1]
        if d1 > 0.8 and d2 > 0.8:
            g[i] = True
        elif d1 < -0.8 and d2 < -0.8:
            g[i] = True
    return g


def drop_restart_transients(t, y, sigma):
    """After a long sampling gap, a short decaying elevation is a restart
    transient, not a change. Return indices to exclude from shape analysis."""
    n = len(t)
    drop = set()
    for i in range(1, n):
        if t[i] - t[i - 1] < 4.0:
            continue
        # window: readings within 4 days after the restart
        j = i
        while j < n and t[j] - t[i] <= 4.0:
            j += 1
        win = list(range(i, j))
        if len(win) < 2 or j >= n:
            continue
        pre = median(y[max(0, i - 6):i])
        after = median(y[j:j + 6])
        first = y[i]
        last = y[win[-1]]
        decays = first - last > 2.0 * sigma
        returns = abs(after - pre) < max(2.5 * sigma, 0.10)
        elevated = first - pre > max(3.0 * sigma, 0.12)
        # A genuine spike whose rise fell inside the gap also decays and
        # returns, but it holds several strongly elevated readings; a
        # restart transient is strong only at its first reading.
        strong = sum(1 for q in win if y[q] - pre > max(3.0 * sigma, 0.35))
        if elevated and decays and returns and strong < 3:
            drop.update(win)
    return drop


# ---------- model scanning (least squares with prefix sums) ----------

class Prefix:
    def __init__(self, t, y):
        n = len(y)
        self.n = n
        self.t = t
        self.y = y
        self.sy = [0.0] * (n + 1)
        self.syy = [0.0] * (n + 1)
        self.st = [0.0] * (n + 1)
        self.stt = [0.0] * (n + 1)
        self.sty = [0.0] * (n + 1)
        self.st2 = [0.0] * (n + 1)
        self.st3 = [0.0] * (n + 1)
        self.st4 = [0.0] * (n + 1)
        self.st2y = [0.0] * (n + 1)
        for i in range(n):
            ti = t[i]
            t2 = ti * ti
            self.sy[i + 1] = self.sy[i] + y[i]
            self.syy[i + 1] = self.syy[i] + y[i] * y[i]
            self.st[i + 1] = self.st[i] + ti
            self.stt[i + 1] = self.stt[i] + t2
            self.sty[i + 1] = self.sty[i] + ti * y[i]
            self.st2[i + 1] = self.st2[i] + t2
            self.st3[i + 1] = self.st3[i] + t2 * ti
            self.st4[i + 1] = self.st4[i] + t2 * t2
            self.st2y[i + 1] = self.st2y[i] + t2 * y[i]

    def sse_const(self, a, b):
        """SSE of a constant fit on y[a:b]."""
        m = b - a
        if m <= 0:
            return 0.0
        s = self.sy[b] - self.sy[a]
        return (self.syy[b] - self.syy[a]) - s * s / m

    def sse_line(self, a, b):
        """SSE of a linear fit on y[a:b]; returns (sse, slope, intercept)."""
        m = b - a
        if m < 2:
            return 0.0, 0.0, (self.y[a] if m == 1 else 0.0)
        st = self.st[b] - self.st[a]
        sy = self.sy[b] - self.sy[a]
        stt = self.stt[b] - self.stt[a]
        sty = self.sty[b] - self.sty[a]
        syy = self.syy[b] - self.syy[a]
        den = m * stt - st * st
        if den <= 1e-12:
            return sse_const_from(syy, sy, m), 0.0, sy / m
        slope = (m * sty - st * sy) / den
        inter = (sy - slope * st) / m
        sse = syy - 2.0 * inter * sy - 2.0 * slope * sty + m * inter * inter \
            + 2.0 * inter * slope * st + slope * slope * stt
        return max(sse, 0.0), slope, inter


def sse_const_from(syy, sy, m):
    return syy - sy * sy / m


def scan_step(pf, kmin, kmax):
    sy, syy, n = pf.sy, pf.syy, pf.n
    syn, syyn = sy[n], syy[n]
    best_k, best = None, None
    for k in range(kmin, kmax + 1):
        s1 = sy[k]
        s2 = syn - s1
        c = (syy[k] - s1 * s1 / k) + ((syyn - syy[k]) - s2 * s2 / (n - k))
        if best is None or c < best:
            best, best_k = c, k
    return best_k, best


def scan_rise(pf, kmin, kmax):
    """Continuous constant-then-rising fit: the post segment is a line that
    starts at the pre-segment level at the breakpoint, so the breakpoint
    itself estimates the onset. O(n) via prefix sums."""
    best_k, best, best_slope = None, None, 0.0
    t, n = pf.t, pf.n
    sy_a, syy_a, st_a, stt_a, sty_a = pf.sy, pf.syy, pf.st, pf.stt, pf.sty
    syn, syyn, stn, sttn, styn = sy_a[n], syy_a[n], st_a[n], stt_a[n], sty_a[n]
    for k in range(kmin, kmax + 1):
        m = n - k
        syk = sy_a[k]
        lev1 = syk / k
        tk = t[k]
        sty = styn - sty_a[k]
        sy = syn - syk
        st = stn - st_a[k]
        stt = sttn - stt_a[k]
        syy = syyn - syy_a[k]
        num = (sty - tk * sy) - lev1 * (st - tk * m)
        den = stt - 2.0 * tk * st + tk * tk * m
        if den <= 1e-12:
            continue
        b = num / den
        if b <= 0:
            continue
        syy_c = syy - 2.0 * lev1 * sy + m * lev1 * lev1
        sse_post = syy_c - 2.0 * b * num + b * b * den
        c = (syy_a[k] - syk * syk / k) + max(sse_post, 0.0)
        if best is None or c < best:
            best, best_k, best_slope = c, k, b
    return best_k, best, best_slope


def scan_quad(pf, kmin, kmax):
    """Continuous constant-then-accelerating fit: post segment is
    lev1 + b*(t - t_k)^2 with b > 0. The breakpoint is the onset."""
    best_k, best = None, None
    t, n = pf.t, pf.n
    sy_a, syy_a, st_a = pf.sy, pf.syy, pf.st
    st2_a, st3_a, st4_a, sty_a, st2y_a = pf.st2, pf.st3, pf.st4, pf.sty, pf.st2y
    syn, syyn, stn = sy_a[n], syy_a[n], st_a[n]
    st2n, st3n, st4n, styn, st2yn = st2_a[n], st3_a[n], st4_a[n], sty_a[n], st2y_a[n]
    for k in range(kmin, kmax + 1):
        m = n - k
        syk = sy_a[k]
        lev1 = syk / k
        tk = t[k]
        tk2 = tk * tk
        sy = syn - syk
        st = stn - st_a[k]
        st2 = st2n - st2_a[k]
        st3 = st3n - st3_a[k]
        st4 = st4n - st4_a[k]
        sty = styn - sty_a[k]
        st2y = st2yn - st2y_a[k]
        syy = syyn - syy_a[k]
        # u = (t - tk)^2 ; num = sum(u*(y-lev1)) ; den = sum(u^2)
        num = (st2y - 2.0 * tk * sty + tk2 * sy) - lev1 * (st2 - 2.0 * tk * st + tk2 * m)
        den = st4 - 4.0 * tk * st3 + 6.0 * tk2 * st2 - 4.0 * tk2 * tk * st + tk2 * tk2 * m
        if den <= 1e-12:
            continue
        b = num / den
        if b <= 0:
            continue
        syy_c = syy - 2.0 * lev1 * sy + m * lev1 * lev1
        sse_post = syy_c - 2.0 * b * num + b * b * den
        c = (syy_a[k] - syk * syk / k) + max(sse_post, 0.0)
        if best is None or c < best:
            best, best_k = c, k
    return best_k, best


def scan_recovery(pf, k1):
    """Best second breakpoint after k1 for a three-constant (spike) fit."""
    best_k, best = None, None
    base = pf.sse_const(0, k1)
    for k2 in range(k1 + 3, pf.n - 2):
        c = base + pf.sse_const(k1, k2) + pf.sse_const(k2, pf.n)
        if best is None or c < best:
            best, best_k = c, k2
    return best_k, best


# ---------- robust level helpers ----------

def level(xs):
    return median(xs)


def robust_cost(y, model_fn, c):
    return sum(huber(yi - model_fn(i), c) for i, yi in enumerate(y))


def window_medians(t, y, w=5):
    # Rolling median with a maintained sorted window (bisect insert /
    # delete are C-speed memmoves for these tiny windows).
    import bisect
    n = len(y)
    out = [0.0] * n
    half = w // 2
    win = []
    for i in range(n):
        a = i - half
        b = i + half + 1
        if a < 0:
            a = 0
        if b > n:
            b = n
        if i == 0:
            win = sorted(y[a:b])
            cur_a, cur_b = a, b
        else:
            while cur_a < a:
                del win[bisect.bisect_left(win, y[cur_a])]
                cur_a += 1
            while cur_b < b:
                bisect.insort(win, y[cur_b])
                cur_b += 1
        m = len(win)
        mid = m // 2
        out[i] = win[mid] if m % 2 else 0.5 * (win[mid - 1] + win[mid])
    return out


def count_blocks(sm, lev1, sig_r):
    """Count separated elevated blocks whose peak is a real elevation
    (recurring operating levels), ignoring noise wiggles. Returns
    (count, end index of the last block)."""
    cn = len(sm)
    band_blk = lev1 + max(2.0 * sig_r, 0.08)
    band_hi = lev1 + max(3.5 * sig_r, 0.15)
    band_lo = lev1 + max(1.5 * sig_r, 0.05)
    blocks = 0
    last_end = -1
    i = 0
    while i < cn:
        if sm[i] > band_blk:
            j = i
            peak = sm[i]
            while j < cn and sm[j] > band_lo:
                peak = max(peak, sm[j])
                j += 1
            if peak > band_hi and j - i >= 2:
                blocks += 1
                last_end = j - 1
            i = j
        else:
            i += 1
    return blocks, last_end


def huber_two_const(cy, k, c):
    lev1 = median(cy[:k])
    lev2 = median(cy[k:])
    return (sum(huber(x - lev1, c) for x in cy[:k])
            + sum(huber(x - lev2, c) for x in cy[k:]))


def _basis(kind, dt):
    if dt <= 0.0:
        return 0.0
    if kind == "lin":
        return dt
    if kind == "quad":
        return dt * dt
    return math.sqrt(dt)


def prefix_medians(cy):
    """Median of every prefix cy[:j+1] via two heaps: O(n log n) once
    instead of a fresh sort per candidate breakpoint."""
    import heapq
    lo = []  # max-heap via negatives
    hi = []
    out = []
    for x in cy:
        if not lo or x <= -lo[0]:
            heapq.heappush(lo, -x)
        else:
            heapq.heappush(hi, x)
        if len(lo) > len(hi) + 1:
            heapq.heappush(hi, -heapq.heappop(lo))
        elif len(lo) < len(hi):
            heapq.heappush(lo, -heapq.heappop(hi))
        if len(lo) > len(hi):
            out.append(-lo[0])
        else:
            out.append(0.5 * (-lo[0] + hi[0]))
    return out


def huber_rise_cost(ct, cy, j, kind, c, pmed=None):
    """Robust cost of a continuous rise of the given shape starting at
    index j from the pre-onset level; None if the fitted slope is not
    positive. Shapes: lin, quad (accelerating), sqrt (decelerating),
    kink (two slopes, slow then fast)."""
    cn = len(cy)
    if j is None or j < 2 or j >= cn - 1:
        return None
    lev1 = pmed[j - 1] if pmed is not None else median(cy[:j])
    tj = ct[j]
    if kind == "kink":
        span = ct[-1] - tj
        if span <= 0:
            return None
        kink_t = 0.4 * span
        s11 = s12 = s22 = r1 = r2 = 0.0
        for i in range(j, cn):
            dt = ct[i] - tj
            f1 = min(dt, kink_t)
            f2 = max(0.0, dt - kink_t)
            d = cy[i] - lev1
            s11 += f1 * f1
            s12 += f1 * f2
            s22 += f2 * f2
            r1 += f1 * d
            r2 += f2 * d
        det = s11 * s22 - s12 * s12
        if det <= 0:
            return None
        b1 = (r1 * s22 - r2 * s12) / det
        b2 = (r2 * s11 - r1 * s12) / det
        if b1 < 0:
            b1 = 0.0
            b2 = r2 / s22 if s22 > 0 else 0.0
        if b2 < 0:
            b2 = 0.0
            b1 = r1 / s11 if s11 > 0 else 0.0
        if b1 <= 0 and b2 <= 0:
            return None
        if b1 * kink_t < 0.08:
            return None  # flat first stage: that is a step, not a rise
        cost = 0.0
        cc = c
        for i in range(j):
            r = cy[i] - lev1
            a = r if r >= 0.0 else -r
            cost += 0.5 * r * r if a <= cc else cc * (a - 0.5 * cc)
        for i in range(j, cn):
            dt = ct[i] - tj
            r = cy[i] - lev1 - b1 * min(dt, kink_t) - b2 * max(0.0, dt - kink_t)
            a = r if r >= 0.0 else -r
            cost += 0.5 * r * r if a <= cc else cc * (a - 0.5 * cc)
        return cost
    num = 0.0
    den = 0.0
    if kind == "lin":
        for i in range(j, cn):
            f = ct[i] - tj
            if f > 0.0:
                num += f * (cy[i] - lev1)
                den += f * f
    elif kind == "quad":
        for i in range(j, cn):
            f = ct[i] - tj
            if f > 0.0:
                f = f * f
                num += f * (cy[i] - lev1)
                den += f * f
    else:  # sqrt
        for i in range(j, cn):
            f = ct[i] - tj
            if f > 0.0:
                f = math.sqrt(f)
                num += f * (cy[i] - lev1)
                den += f * f
    if den <= 0.0:
        return None
    b = num / den
    if b <= 0.0:
        return None
    cost = 0.0
    cc = c
    for i in range(j):
        r = cy[i] - lev1
        a = r if r >= 0.0 else -r
        cost += 0.5 * r * r if a <= cc else cc * (a - 0.5 * cc)
    if kind == "lin":
        for i in range(j, cn):
            f = ct[i] - tj
            r = cy[i] - lev1 - (b * f if f > 0.0 else 0.0)
            a = r if r >= 0.0 else -r
            cost += 0.5 * r * r if a <= cc else cc * (a - 0.5 * cc)
    elif kind == "quad":
        for i in range(j, cn):
            f = ct[i] - tj
            r = cy[i] - lev1 - (b * f * f if f > 0.0 else 0.0)
            a = r if r >= 0.0 else -r
            cost += 0.5 * r * r if a <= cc else cc * (a - 0.5 * cc)
    else:
        for i in range(j, cn):
            f = ct[i] - tj
            r = cy[i] - lev1 - (b * math.sqrt(f) if f > 0.0 else 0.0)
            a = r if r >= 0.0 else -r
            cost += 0.5 * r * r if a <= cc else cc * (a - 0.5 * cc)
    return cost


def rise_total(ct, cy, j, kind):
    """Fitted total rise (log units) of a rise model at breakpoint j."""
    cn = len(cy)
    lev1 = median(cy[:j])
    tj = ct[j]
    span = ct[-1] - tj
    if kind == "kink":
        kink_t = 0.4 * span
        s11 = s12 = s22 = r1 = r2 = 0.0
        for i in range(j, cn):
            dt = ct[i] - tj
            f1 = min(dt, kink_t)
            f2 = max(0.0, dt - kink_t)
            d = cy[i] - lev1
            s11 += f1 * f1
            s12 += f1 * f2
            s22 += f2 * f2
            r1 += f1 * d
            r2 += f2 * d
        det = s11 * s22 - s12 * s12
        if det <= 0:
            return 0.0
        b1 = max(0.0, (r1 * s22 - r2 * s12) / det)
        b2 = max(0.0, (r2 * s11 - r1 * s12) / det)
        return b1 * kink_t + b2 * (span - kink_t)
    num = 0.0
    den = 0.0
    for i in range(j, cn):
        f = _basis(kind, ct[i] - tj)
        num += f * (cy[i] - lev1)
        den += f * f
    if den <= 0.0:
        return 0.0
    return max(0.0, num / den) * _basis(kind, span)


def huber_refine(ct, cy, j0, kind, c, pmed=None):
    """Local robust-cost scan for the best rise breakpoint near j0:
    coarse pass at stride 8, then a stride-2 pass around the winner."""
    cn = len(cy)
    if j0 is None:
        return None
    if pmed is None:
        pmed = prefix_medians(cy)
    lo = max(3, j0 - 40)
    hi = min(cn - 4, j0 + 15)
    best_j = None
    best_cost = None
    j = lo
    while j <= hi:
        cost = huber_rise_cost(ct, cy, j, kind, c, pmed)
        if cost is not None and (best_cost is None or cost < best_cost):
            best_cost = cost
            best_j = j
        j += 8
    if best_j is None:
        return None
    for j in range(max(lo, best_j - 8), min(hi, best_j + 8) + 1, 2):
        cost = huber_rise_cost(ct, cy, j, kind, c, pmed)
        if cost is not None and cost < best_cost:
            best_cost = cost
            best_j = j
    return best_j


def coarse_seed(ct, cy, kind, c, pmed=None):
    """Coarse global scan for a rise breakpoint seed: the least-squares
    scans can seed far from the robust optimum (a decelerating rise
    seeds late), so sample the whole range before refining."""
    cn = len(cy)
    if pmed is None:
        pmed = prefix_medians(cy)
    step = max(1, cn // 20)
    best_j = None
    best_cost = None
    j = 4
    while j <= cn - 5:
        cost = huber_rise_cost(ct, cy, j, kind, c, pmed)
        if cost is not None and (best_cost is None or cost < best_cost):
            best_cost = cost
            best_j = j
        j += step
    return best_j


def rise_onset(ct, cy, sm, kind, j, sig_r):
    if kind == "lin":
        # Rescan the breakpoint with the pre-onset level held fixed:
        # letting the level refit at each candidate lets an early
        # breakpoint win by fitting a lower baseline to fewer readings.
        cn = len(cy)
        lev1 = median(cy[:j])
        c_hub = max(2.5 * sig_r, 0.05)
        # Rank candidates on a thinned series for large cases; the
        # breakpoint only needs index accuracy within one stride.
        if cn > 1500:
            stride = cn // 1500 + 1
            idx2 = list(range(0, cn, stride))
            if idx2[-1] != cn - 1:
                idx2.append(cn - 1)
            ct2 = [ct[i] for i in idx2]
            cy2 = [cy[i] for i in idx2]
            j2 = min(range(len(idx2)), key=lambda i: abs(idx2[i] - j))
            lev1_2 = median(cy2[:j2]) if j2 >= 3 else lev1
            best_j2, best_cost = j2, None
            for cand in range(max(3, j2 - 12), min(len(cy2) - 4, j2 + 15) + 1):
                tj = ct2[cand]
                num = 0.0
                den = 0.0
                for i in range(cand, len(cy2)):
                    f = ct2[i] - tj
                    if f > 0:
                        num += f * (cy2[i] - lev1_2)
                        den += f * f
                if den <= 0:
                    continue
                b = num / den
                if b <= 0:
                    continue
                cost = sum(huber(cy2[i] - lev1_2, c_hub) for i in range(cand))
                for i in range(cand, len(cy2)):
                    cost += huber(cy2[i] - lev1_2 - b * max(ct2[i] - tj, 0.0), c_hub)
                if best_cost is None or cost < best_cost:
                    best_cost, best_j2 = cost, cand
            jf = idx2[best_j2]
            return 0.5 * (ct[max(jf - 1, 0)] + ct[min(jf, cn - 1)])
        best_j, best_cost = j, None
        for cand in range(max(3, j - 20), min(cn - 4, j + 25) + 1):
            tj = ct[cand]
            num = 0.0
            den = 0.0
            for i in range(cand, cn):
                f = ct[i] - tj
                if f > 0:
                    num += f * (cy[i] - lev1)
                    den += f * f
            if den <= 0:
                continue
            b = num / den
            if b <= 0:
                continue
            cost = sum(huber(cy[i] - lev1, c_hub) for i in range(cand))
            for i in range(cand, cn):
                cost += huber(cy[i] - lev1 - b * max(ct[i] - tj, 0.0), c_hub)
            if best_cost is None or cost < best_cost:
                best_cost, best_j = cost, cand
        return 0.5 * (ct[max(best_j - 1, 0)] + ct[min(best_j, cn - 1)])
    cn = len(ct)
    if kind == "quad":
        # Rescan with the baseline level held at the early-segment
        # level: a free level lets an early breakpoint absorb the
        # flat pre-onset stretch into a slow quadratic start.
        if cn > 1500:
            stride = cn // 1500 + 1
            idx2 = list(range(0, cn, stride))
            if idx2[-1] != cn - 1:
                idx2.append(cn - 1)
            ct2 = [ct[i] for i in idx2]
            cy2 = [cy[i] for i in idx2]
            j2 = min(range(len(idx2)), key=lambda i: abs(idx2[i] - j))
            onset2 = rise_onset(ct2, cy2, sm, "quad", j2, sig_r)
            return onset2
        lev1e = median(cy[:max(6, cn // 5)])
        c_hub = max(2.5 * sig_r, 0.05)
        best_j, best_cost = j, None
        cand = max(6, j - 25)
        hi = min(cn - 4, j + 30)
        while cand <= hi:
            tj = ct[cand]
            num = 0.0
            den = 0.0
            for i in range(cand, cn):
                f = ct[i] - tj
                if f > 0.0:
                    f = f * f
                    num += f * (cy[i] - lev1e)
                    den += f * f
            if den > 0.0:
                b = num / den
                if b > 0.0:
                    cost = 0.0
                    for i in range(cand):
                        r = cy[i] - lev1e
                        a = r if r >= 0.0 else -r
                        cost += 0.5 * r * r if a <= c_hub else c_hub * (a - 0.5 * c_hub)
                    for i in range(cand, cn):
                        f = ct[i] - tj
                        r = cy[i] - lev1e - (b * f * f if f > 0.0 else 0.0)
                        a = r if r >= 0.0 else -r
                        cost += 0.5 * r * r if a <= c_hub else c_hub * (a - 0.5 * c_hub)
                    if best_cost is None or cost < best_cost:
                        best_cost, best_j = cost, cand
            cand += 2
        return 0.5 * (ct[max(best_j - 1, 0)] + ct[min(best_j, cn - 1)])
    # sqrt / kink leave the baseline immediately: refine the model
    # breakpoint with a sustained band crossing near it.
    lev1 = median(cy[:j])
    total = rise_total(ct, cy, j, kind)
    if kind == "sqrt":
        # The sqrt cost surface is flat in the breakpoint and biases it
        # late; take the earliest breakpoint within tolerance of the
        # best cost.
        c_hub = max(2.5 * sig_r, 0.05)
        best = huber_rise_cost(ct, cy, j, kind, c_hub)
        if best is not None:
            step_j = 4 if cn > 1500 else 1
            for cand_j in range(max(3, j - 15), j, step_j):
                cst = huber_rise_cost(ct, cy, cand_j, kind, c_hub)
                if cst is not None and cst <= best * 1.03:
                    j = cand_j
                    break
            lev1 = median(cy[:j])
            total = rise_total(ct, cy, j, kind)
        # The fitted curve leaves the baseline at tj itself; a band
        # crossing only adds delay on a decelerating rise.
        return 0.5 * (ct[max(j - 1, 0)] + ct[min(j, cn - 1)])
    else:
        # kink: onset from the fitted first-stage slope — the time the
        # fitted curve leaves the baseline band. A raw band crossing
        # is fragile when the first stage is slow.
        tj = ct[j]
        span = ct[-1] - tj
        kink_t = 0.4 * span
        s11 = s12 = s22 = s1y = s2y = 0.0
        for i in range(j, cn):
            d = ct[i] - tj
            if d <= 0.0:
                continue
            f1 = d if d < kink_t else kink_t
            f2 = d - kink_t if d > kink_t else 0.0
            r = cy[i] - lev1
            s11 += f1 * f1
            s12 += f1 * f2
            s22 += f2 * f2
            s1y += f1 * r
            s2y += f2 * r
        det = s11 * s22 - s12 * s12
        b1 = (s1y * s22 - s2y * s12) / det if det > 0.0 else 0.0
        if b1 > 0.0 and total > 0.0:
            onset_t = tj + 0.05 * total / b1
            if onset_t > tj + 0.25 * span:
                onset_t = tj + 0.25 * span
            if onset_t < tj - 2.0:
                onset_t = tj - 2.0
            return onset_t
        return 0.5 * (ct[max(j - 1, 0)] + ct[min(j, cn - 1)])
    return 0.5 * (ct[max(j - 1, 0)] + ct[min(j, cn - 1)])


# ---------- main classification ----------

def classify(t_all, v_all):
    n_all = len(t_all)
    if n_all == 0:
        return {"label": "insufficient_data", "onset_time": None}
    inactive = split_inactive(v_all, t_all)
    act_idx = [i for i in range(n_all) if not inactive[i]]
    # Rule A: fewer than 15 active readings.
    if len(act_idx) < 15:
        return {"label": "insufficient_data", "onset_time": None}
    t = [t_all[i] for i in act_idx]
    v = [v_all[i] for i in act_idx]
    # Rule B: active span under 14 days.
    if t[-1] - t[0] < 14.0:
        return {"label": "insufficient_data", "onset_time": None}
    y = [math.log(max(x, 1e-9)) for x in v]
    n = len(y)

    # Noise scale from first differences (robust).
    diffs = [y[i + 1] - y[i] for i in range(n - 1)]
    sigma = max(mad_sigma(diffs) / math.sqrt(2.0), 0.02)

    glitch = mark_glitches(t, y)
    drop = drop_restart_transients(t, y, sigma)
    keep = [i for i in range(n) if not glitch[i] and i not in drop]
    if len(keep) < 10:
        keep = [i for i in range(n) if not glitch[i]]
    if len(keep) < 8:
        return {"label": "insufficient_data", "onset_time": None}
    ct = [t[i] for i in keep]
    cy = [y[i] for i in keep]
    cn = len(cy)
    pf = Prefix(ct, cy)
    sm = window_medians(ct, cy, 5)

    sse0 = pf.sse_const(0, cn)
    kmin = 4
    kmax = cn - 5
    if kmax < kmin:
        return {"label": "insufficient_data", "onset_time": None}

    k_step, sse_step = scan_step(pf, kmin, kmax)
    k_rise, sse_rise, slope_rise = scan_rise(pf, kmin, kmax)
    k_quad, sse_quad = scan_quad(pf, kmin, kmax)

    # Robust levels at the step candidate.
    lev1 = level(cy[:k_step])
    lev2 = level(cy[k_step:])
    delta = lev2 - lev1
    # Level-noise scale: MAD of residuals around local medians.
    resid = [cy[i] - sm[i] for i in range(cn)]
    sig_r = max(mad_sigma(resid), sigma, 0.02)
    pre_diffs = [cy[i + 1] - cy[i] for i in range(max(k_step - 1, 0))]
    sig_pre = max(mad_sigma(pre_diffs) / math.sqrt(2.0), 0.02) if len(pre_diffs) >= 4 else sig_r

    def se(m1, m2, s=None):
        s = sig_pre if s is None else s
        return 1.5 * s * math.sqrt(1.0 / max(m1, 1) + 1.0 / max(m2, 1))

    se_delta = se(k_step, cn - k_step, sig_r)
    delta_min = max(4.0 * se_delta, 0.09)
    step_found = delta > delta_min

    # --- spike scan (peak-based, independent of the step delta) ---
    spike = find_spike(ct, cy, sm, sig_r, sig_pre)

    # --- rule C: unconfirmed upward departure at the very end ---
    tail = tail_departure(t, y, glitch, sm, keep, lev1, sig_r)
    if tail is not None:
        count, first_t, pre_t = tail
        if 2 <= count <= 5:
            mid = 0.5 * (pre_t + first_t)
            if t[-1] - mid < 7.0:
                earlier = step_found and ct[k_step] < first_t - 4.0
                # A return to an earlier high regime does not trigger C.
                tail_level = median(cy[max(0, cn - count):])
                hi_band = tail_level - max(2.0 * sig_r, 0.08)
                earlier_high = False
                pre_cy = cy[:max(0, cn - count)]
                for idx in range(len(pre_cy)):
                    if pre_cy[idx] >= hi_band:
                        window = pre_cy[max(0, idx - 1):idx + 3]
                        if sum(1 for x in window if x >= hi_band - sig_r) >= 2:
                            earlier_high = True
                            break
                if not earlier and not earlier_high and not restart_transient_tail(t, y, inactive, act_idx, count, sig_r):
                    return {"label": "insufficient_data", "onset_time": None}

    spike_unconfirmed = False
    if spike is not None:
        k1, k2, lev_s1 = spike
        onset = onset_walkback(ct, cy, sm, k1, lev_s1, sig_r,
                               level(cy[k1:k2]) - lev_s1, wb_hint=k2)
        if confirmed(ct, onset):
            return {"label": "spike_recovery", "onset_time": onset}
        # An unconfirmed spike candidate (e.g. an early temporary block)
        # must not mask a confirmed step or rise later in the series.
        spike_unconfirmed = True

    # --- operating-level veto: repeated returns to the old level with an
    # unmoved lower quartile mean the median shift is a mode mix ---
    post = cy[k_step:]
    # Lower-quartile shift between time halves: stationary operating
    # levels leave it unmoved wherever the step split lands.
    t_mid = 0.5 * (ct[0] + ct[-1])
    first_half = [cy[i] for i in range(cn) if ct[i] < t_mid]
    second_half = [cy[i] for i in range(cn) if ct[i] >= t_mid]
    q_pre = quantile(first_half, 0.25) if first_half else quantile(cy[:k_step], 0.25)
    q_post = quantile(second_half, 0.25) if second_half else quantile(post, 0.25)
    blocks, last_block_end = count_blocks(sm, quantile(cy, 0.25), sig_r)
    # A persistent final block (a step's plateau running to the end,
    # possibly after an early temporary block) is not a mode mix.
    persistent_tail = last_block_end >= cn - 3
    modes_veto = q_post - q_pre < max(2.0 * se(len(first_half), len(second_half)), 0.08) \
        and (blocks >= 3 or (blocks >= 2 and not persistent_tail))

    # --- rise candidates: robust model comparison ---
    # Candidate rise shapes: linear, quadratic (accelerating), square
    # root (decelerating) and two-slope (slow then fast), each continuous
    # from the pre-onset level.
    c_hub = max(2.5 * sig_r, 0.05)
    step_cost = huber_two_const(cy, k_step, c_hub)
    med_cy = median(cy)
    const_cost = sum(huber(x - med_cy, c_hub) for x in cy)
    rise_cands = []
    seed_lin = k_rise if k_rise is not None else k_step
    # Least-squares gate: when neither rise scan beats the step scan,
    # the robust rise search cannot win either — skip it (flat and
    # plain-step cases stay fast at n=30000).
    sse_const = pf.sse_const(0, cn) if hasattr(pf, "sse_const") else None
    rise_plausible = True
    if sse_rise is not None and sse_step is not None:
        best_rise_sse = min(x for x in (sse_rise, sse_quad) if x is not None) \
            if sse_quad is not None else sse_rise
        if step_found:
            rise_plausible = best_rise_sse < 0.99 * sse_step
        elif sse_const:
            rise_plausible = best_rise_sse < 0.95 * sse_const
    # Candidate search on a thinned series when the case is large: the
    # robust cost of every candidate is O(n), and the 1.2s case cap
    # leaves no room for hundreds of full-length evaluations at
    # n=30000. Breakpoints map back to the full series, where costs
    # and onsets are computed exactly.
    if rise_plausible and cn > 1500:
        stride = cn // 1500 + 1
        idx2 = list(range(0, cn, stride))
        if idx2[-1] != cn - 1:
            idx2.append(cn - 1)
        ct2 = [ct[i] for i in idx2]
        cy2 = [cy[i] for i in idx2]
        pmed2 = prefix_medians(cy2)
        pmed_full = prefix_medians(cy)
        seed2 = min(range(len(idx2)), key=lambda i: abs(idx2[i] - seed_lin))
        thin_cands = []
        for kind in ("lin", "quad", "sqrt", "kink"):
            seeds = [seed2, coarse_seed(ct2, cy2, kind, c_hub, pmed2)]
            if kind == "quad" and k_quad is not None:
                seeds.append(min(range(len(idx2)), key=lambda i: abs(idx2[i] - k_quad)))
            for seed in seeds:
                if seed is None:
                    continue
                j2 = huber_refine(ct2, cy2, seed, kind, c_hub, pmed2)
                if j2 is None:
                    continue
                thin_cands.append((kind, idx2[j2], huber_rise_cost(ct2, cy2, j2, kind, c_hub, pmed2)))
        thin_cands = [c for c in thin_cands if c[2] is not None]
        for kind in ("lin", "quad", "sqrt", "kink"):
            same = [c for c in thin_cands if c[0] == kind]
            if not same:
                continue
            _k, jf, _tc = min(same, key=lambda c: c[2])
            rise_cands.append((kind, jf, huber_rise_cost(ct, cy, jf, kind, c_hub, pmed_full)))
    elif rise_plausible:
        pmed_full = prefix_medians(cy)
        for kind in ("lin", "quad", "sqrt", "kink"):
            seeds = [seed_lin, coarse_seed(ct, cy, kind, c_hub, pmed_full)]
            if kind == "quad" and k_quad is not None:
                seeds.append(k_quad)
            for seed in seeds:
                if seed is None:
                    continue
                j = huber_refine(ct, cy, seed, kind, c_hub, pmed_full)
                if j is not None:
                    rise_cands.append((kind, j, huber_rise_cost(ct, cy, j, kind, c_hub, pmed_full)))
    rise_cands = [c for c in rise_cands if c[2] is not None]
    if rise_cands and not modes_veto:
        rise_kind, rise_j, rise_cost = min(rise_cands, key=lambda c: c[2])
        # The two-slope model has an extra parameter and can absorb a
        # pre-onset drift as its first stage; it must win decisively.
        if rise_kind == "kink":
            others = [c for c in rise_cands if c[0] != "kink"]
            if others:
                okind, oj, ocost = min(others, key=lambda c: c[2])
                if ocost <= rise_cost / 0.97:
                    rise_kind, rise_j, rise_cost = okind, oj, ocost
        total = rise_total(ct, cy, rise_j, rise_kind)
        se_tot = se(rise_j, cn - rise_j, sig_r)
        rise_ok = False
        strong_rise = False
        if step_found and rise_cost < step_cost * 0.98:
            rise_ok = True
            strong_rise = rise_cost < step_cost * 0.85
        if not step_found and rise_cost < const_cost * 0.90 \
                and total > max(5.0 * se_tot, 0.15):
            rise_ok = True
        if rise_ok:
            # Shape check by post-segment curvature: cost alone can let
            # a decelerating model mimic an accelerating rise's steep
            # tail (and vice versa), which wrecks the onset. Anchor the
            # quartiles at the earliest plausible breakpoint so a late
            # candidate cannot dilute the curvature.
            j_anchor = min(c[1] for c in rise_cands if c[2] <= rise_cost * 1.15)
            post_span_c = ct[-1] - ct[j_anchor]
            qlev = []
            for qq in range(4):
                lo_t = ct[j_anchor] + 0.25 * qq * post_span_c
                hi_t = ct[j_anchor] + 0.25 * (qq + 1) * post_span_c
                vals = [cy[i] for i in range(j_anchor, cn) if lo_t <= ct[i] <= hi_t]
                qlev.append(median(vals) if vals else None)
            if all(x is not None for x in qlev) and total > 0:
                curv = (qlev[3] - qlev[2]) - (qlev[1] - qlev[0])
                pref = None
                if curv > 0.15 * total:
                    pref = "quad"
                elif curv < -0.15 * total:
                    pref = "sqrt"
                else:
                    pref = "lin"
                if pref is not None and pref != rise_kind \
                        and not (rise_kind == "kink" and pref == "lin"):
                    alt = [c for c in rise_cands if c[0] == pref]
                    if alt:
                        akind, aj, acost = min(alt, key=lambda c: c[2])
                        if acost <= rise_cost * 1.02:
                            rise_kind, rise_j = akind, aj
            # The level must keep climbing well past the onset: a step's
            # post segment is flat, so its mid-post level already
            # matches its end level; every genuine rise shape is still
            # well below its end level at mid-post.
            m_end = max(5, cn // 8)
            lev_end = level(cy[cn - m_end:])
            post_span = ct[-1] - ct[rise_j]
            mid_lo = ct[rise_j] + 0.40 * post_span
            mid_hi = ct[rise_j] + 0.65 * post_span
            mid_vals = [cy[i] for i in range(rise_j, cn) if mid_lo <= ct[i] <= mid_hi]
            if len(mid_vals) < 3:
                mid_vals = [cy[i] for i in range(rise_j, cn)
                            if ct[rise_j] + 0.30 * post_span <= ct[i] <= ct[rise_j] + 0.70 * post_span]
            lev_mid_post = level(mid_vals) if mid_vals else lev_end
            se_tail = se(max(len(mid_vals), 3), m_end, sig_r)
            total = rise_total(ct, cy, rise_j, rise_kind)
            # A decisive cost win needs no corroboration; the mid-level
            # test guards only marginal wins (a step's flat post
            # segment can mimic a rise in cost by a hair).
            if (strong_rise or lev_end - lev_mid_post > max(2.0 * se_tail, 0.20 * total)) \
                    and lev_end >= lev_mid_post - 2.0 * se_tail:
                onset = rise_onset(ct, cy, sm, rise_kind, rise_j, sig_r)
                if confirmed(ct, onset):
                    return {"label": "sustained_rise", "onset_time": onset}
                return {"label": "insufficient_data", "onset_time": None}

    if not step_found or modes_veto:
        if spike_unconfirmed:
            return {"label": "insufficient_data", "onset_time": None}
        return {"label": "no_change", "onset_time": None}

    j_star = edge_seed(ct, cy, sig_r)
    seed = j_star if j_star is not None else k_step
    onset = onset_walkback(ct, cy, sm, seed, lev1, sig_r, delta)
    if confirmed(ct, onset):
        return {"label": "step_stable", "onset_time": onset}
    return {"label": "insufficient_data", "onset_time": None}


def confirmed(ct, onset_time):
    """Confirmed-change support around an onset time: at least 6 readings
    strictly before onset spanning 10 days, at least 7 at/after onset
    spanning 14 days."""
    pre = [x for x in ct if x < onset_time]
    post = [x for x in ct if x >= onset_time]
    if len(pre) < 6 or len(post) < 7:
        return False
    return (pre[-1] - pre[0] >= 10.0) and (post[-1] - post[0] >= 14.0)


def find_spike(ct, cy, sm, sig_r, sig_pre):
    """Locate a spike: an elevated middle segment with recovery to near
    the baseline. Returns (k1, k2, lev1) or None."""
    cn = len(cy)
    # A narrow spike (two elevated readings) is invisible to a
    # 5-reading median; detect and delineate on a 3-reading median.
    sm3 = window_medians(ct, cy, 3)
    p = max(range(cn), key=lambda i: sm3[i])
    base0 = median(cy[:max(6, cn // 4)])
    band = base0 + max(2.0 * sig_r, 0.08)
    if sm3[p] <= band:
        return None
    k1 = p
    while k1 > 0 and sm3[k1 - 1] > band:
        k1 -= 1
    if k1 < 3:
        return None
    lev1 = median(cy[:k1])
    # Recovery is where the smoothed series falls back toward the
    # pre-spike level (relative band: cycles can hold the absolute
    # level above the detection band near the end).
    rec_band = lev1 + 0.35 * (sm3[p] - lev1)
    k2 = p
    while k2 < cn - 1 and not (sm3[k2] <= rec_band and sm3[k2 + 1] <= rec_band):
        k2 += 1
    if k2 - k1 < 2 or cn - k2 < 3:
        return None
    lev_mid = median(cy[k1:k2])
    lev_rec = median(cy[k2:])
    elev = lev_mid - lev1
    dur = ct[k2] - ct[k1]

    def se(m1, m2):
        # sig_r (residual scale around local medians) already removes
        # slow cycles; the pre-segment difference scale does not.
        return 1.5 * sig_r * math.sqrt(1.0 / max(m1, 1) + 1.0 / max(m2, 1))

    if elev <= max(4.0 * se(k1, k2 - k1), 0.15):
        return None
    if dur < 1.5:
        return None
    if lev_rec - lev1 >= max(3.5 * se(k1, cn - k2), 0.35 * elev):
        return None
    if lev_mid - lev_rec <= max(3.5 * se(k2 - k1, cn - k2), 0.25 * elev):
        return None
    # Operating-level veto: several separated elevated blocks with an
    # unmoved lower quartile are recurring modes, not one spike. A block
    # counts only when its peak is a real elevation, so noise wiggles
    # above the band cannot trigger the veto.
    blocks, _last_end = count_blocks(sm, lev1, sig_r)
    if blocks >= 3:
        q_pre = quantile(cy[:k1], 0.25)
        q_post = quantile(cy[k1:], 0.25)
        if q_post - q_pre < max(2.0 * se(k1, cn - k1), 0.08):
            return None
    return k1, k2, lev1


def edge_seed(ct, cy, sig_r):
    """Local-contrast edge detector: the index whose 12-reading median
    contrast is most significant. Robust when the global two-constant
    split is biased by segment-length imbalance."""
    cn = len(cy)
    w = 8 if cn < 60 else 12
    best_j, best_s = None, None
    for j in range(5, cn - 4):
        a = cy[max(0, j - w):j]
        b = cy[j:j + w]
        if len(a) < 4 or len(b) < 4:
            continue
        d = median(b) - median(a)
        s = 1.5 * sig_r * math.sqrt(1.0 / len(a) + 1.0 / len(b))
        score = d / max(s, 1e-9)
        if best_s is None or score > best_s:
            best_s, best_j = score, j
    if best_j is None or best_s < 3.0:
        return None
    return best_j


def onset_walkback(ct, cy, sm, k, lev1, sig_r, delta, wb_hint=None):
    """Local onset refinement. First re-fit the split on a window around the
    scan candidate with robust (median/Huber) costs, then take the first
    sustained crossing of a band set from the local pre-onset level and
    noise. Onset is the midpoint of the bracket between the last in-band
    and first above-band reading. wb_hint caps the refit window (for a
    spike, the recovery start, so the window holds baseline + spike only)."""
    cn = len(cy)
    wa = max(0, k - 30)
    wb = min(cn, k + 30)
    if wb_hint is not None:
        wb = min(wb, wb_hint)
    c_hub = max(2.5 * sig_r, 0.05)
    best_j, best_c = k, None
    for j in range(max(wa + 2, 2), min(wb - 2, cn - 2) + 1):
        l1 = median(cy[wa:j])
        l2 = median(cy[j:wb])
        c = sum(huber(cy[i] - l1, c_hub) for i in range(wa, j)) \
            + sum(huber(cy[i] - l2, c_hub) for i in range(j, wb))
        if best_c is None or c < best_c:
            best_c, best_j = c, j
    j0 = best_j
    pre = cy[max(0, j0 - 14):j0]
    # Lower quartile resists contamination when the refit split sits
    # inside the post segment.
    lev_loc = quantile(pre, 0.25) if pre else lev1
    if len(pre) >= 5:
        pre_d = [pre[i + 1] - pre[i] for i in range(len(pre) - 1)]
        sig_loc = max(mad_sigma(pre_d) / math.sqrt(2.0), 0.02)
    else:
        sig_loc = sig_r
    post_loc = cy[j0:min(cn, j0 + 14)]
    d_loc = (median(post_loc) - lev_loc) if post_loc else delta
    # The refit split j0 is the onset index; adjust it only across the
    # transition itself. Walking back over a threshold at 35% of the
    # jump crosses a finite ramp toward its start, but stops at a
    # gradual pre-step drift, which never reaches that height.
    thr = lev_loc + max(2.0 * sig_loc, 0.35 * d_loc)
    j = j0
    dips = 0
    while j > 1:
        if cy[j - 1] > thr:
            j -= 1
        elif dips < 1 and j > 2 and cy[j - 2] > thr:
            dips += 1
            j -= 1
        else:
            break
    fwd = 0
    while j < cn - 1 and cy[j] <= thr and fwd < 6:
        j += 1
        fwd += 1
    if j <= 0:
        return ct[0]
    return 0.5 * (ct[j - 1] + ct[j])


def onset_rise(ct, cy, sm, k, sig_r):
    """Onset of a rise: intersect the local pre-rise baseline with a line
    fitted to the early part of the climb. A breakpoint fit over the whole
    rise is biased early when the rise accelerates, and a band crossing
    chases a noisy baseline; the early-climb line extrapolated back to the
    baseline lands where the departure began."""
    cn = len(cy)
    lev1 = median(cy[:k]) if k >= 3 else median(cy[max(0, k - 6):min(cn, k + 8)])
    start = None
    for i in range(max(0, k - 6), cn - 1):
        if sm[i] > lev1 + max(2.0 * sig_r, 0.06) and sm[i + 1] > lev1 + max(2.0 * sig_r, 0.06):
            start = i
            break
    pts = []
    total = rise_total(ct, cy, k, "lin")
    if total > 0:
        # Fit the line on the middle of the climb, starting where the
        # smoothed series sustainably enters that band: pre-onset cycle
        # upswings sit below it and cannot shallow the slope.
        lo_band = lev1 + 0.15 * total
        start2 = None
        for i in range(max(0, k - 4), cn - 1):
            if sm[i] > lo_band and sm[i + 1] > lo_band:
                start2 = i
                break
        if start2 is not None:
            pts = [i for i in range(start2, cn)
                   if lo_band <= cy[i] <= lev1 + 0.70 * total]
    if len(pts) < 3 and start is not None:
        for i in range(start, cn):
            if sm[i] > lev1 + 0.8:
                break
            if ct[i] >= ct[k] - 2.0 and cy[i] <= lev1 + 0.55:
                pts.append(i)
    if len(pts) >= 3:
        m = len(pts)
        st = sum(ct[i] for i in pts)
        sy = sum(cy[i] for i in pts)
        stt = sum(ct[i] * ct[i] for i in pts)
        sty = sum(ct[i] * cy[i] for i in pts)
        den = m * stt - st * st
        if den > 1e-12:
            slope = (m * sty - st * sy) / den
            if slope > 0:
                inter = (sy - slope * st) / m
                t_star = (lev1 - inter) / slope
                lo = ct[k] - 4.0
                hi = ct[k] + 12.0
                return max(ct[0], min(ct[-1], max(lo, min(hi, t_star))))
    k = max(1, min(k, cn - 1))
    return 0.5 * (ct[k - 1] + ct[k])


def tail_departure(t, y, glitch, sm, keep, lev1, sig_r):
    """Detect an upward departure confined to the tail (rule C). The
    baseline is the local level just before the tail, so a flat series
    whose early level sits slightly below its late level is not mistaken
    for a departure. The smoothed cleaned series defines the elevated
    suffix; the count is of elevated readings with glitches excluded,
    while the returned times use the full active timestamps. Returns
    (count, first_elevated_time, last_pre_departure_time) or None."""
    cn = len(sm)
    if cn < 8:
        return None
    cy = [y[i] for i in keep]
    ct = [t[i] for i in keep]
    # Local baseline from the readings before the last stretch.
    base = median(cy[max(0, cn - 16):max(1, cn - 6)])
    band_sm = base + max(2.0 * sig_r, 0.08)
    band_raw = base + max(2.2 * sig_r, 0.09)
    s = cn
    dips = 0
    while s > 0:
        if sm[s - 1] > band_sm:
            s -= 1
        elif dips < 1 and s > 1 and sm[s - 2] > band_sm:
            dips += 1
            s -= 1
        else:
            break
    if s == cn or s == 0:
        return None
    # The smoothed suffix can start one reading late when the tail holds
    # only two elevated readings; extend over contiguous raw elevations.
    while s > 0 and cy[s - 1] > band_raw:
        s -= 1
    # Count the trailing elevated run (one dip allowed), so stray noise
    # readings above the band before the departure are not counted and
    # do not pull the midpoint early.
    elevated = []
    dips = 0
    i = cn - 1
    while i >= s:
        if cy[i] > band_raw:
            elevated.append(i)
        elif dips < 1 and i > s and cy[i - 1] > band_raw:
            dips += 1
        else:
            break
        i -= 1
    elevated.reverse()
    if not elevated:
        return None
    f = elevated[0]
    # the segment before the suffix must sit at baseline (a departure,
    # not the continuation of an earlier elevation)
    pre_med = median(cy[max(0, s - 8):s])
    if pre_med > band_sm:
        return None
    first_t = ct[f]
    pre_t = t[keep[f] - 1] if keep[f] > 0 else ct[f]
    return len(elevated), first_t, pre_t


def restart_transient_tail(t, y, inactive, act_idx, count, sig_r):
    """True when the tail elevation sits right after an inactive gap and
    decays — a restart transient, which does not trigger rule C."""
    n = len(t)
    tail_vals = y[n - count:]
    if len(tail_vals) < 2:
        return False
    base = median(y[max(0, n - count - 10):n - count]) if n - count > 0 else tail_vals[0]
    elevation = median(tail_vals) - base
    decays = tail_vals[0] - tail_vals[-1] > max(3.0 * sig_r, 0.25 * elevation)
    # gap before the tail: previous active reading far away, or inactive
    # readings immediately before the tail in the full series
    first_tail_pos = act_idx[n - count]
    gap = False
    if n - count > 0:
        gap = t[n - count] - t[n - count - 1] >= 4.0
    if first_tail_pos > 0 and inactive[first_tail_pos - 1]:
        gap = True
    return decays and gap


# ---------- IO ----------

def solve_one(payload):
    t = [float(x) for x in payload["timestamps"]]
    v = [float(x) for x in payload["values"]]
    return classify(t, v)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    files = []
    if os.path.isdir(in_dir):
        files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if files:
        os.makedirs(out_dir, exist_ok=True)
        for f in files:
            with open(os.path.join(in_dir, f), "r", encoding="utf-8") as fh:
                payload = json.loads(fh.read().strip())
            out = solve_one(payload)
            stem = f[:-3]
            with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
                fh.write(json.dumps(out) + "\n")
    else:
        line = sys.stdin.read().strip()
        if line:
            out = solve_one(json.loads(line))
            sys.stdout.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()

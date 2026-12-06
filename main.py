import os, json
from math import log
from bisect import bisect_left

LABELS = ["sustained_rise", "step_stable", "spike_recovery", "no_change", "insufficient_data"]
INSUFFICIENT = {"label": LABELS[4], "onset_time": None}


def pct(vals, q):
    s = sorted(vals)
    if not s:
        return 0.0
    return s[min(len(s) - 1, int(q * len(s)))]


def med(vals):
    return pct(vals, 0.5)


def avg(vals):
    return sum(vals) / len(vals) if vals else 0.0


def prepare(times, values):
    pairs = sorted((t, log(v)) for t, v in zip(times, values)
                   if v > 0 and v == v and t == t)
    ts = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    order = sorted(range(len(pairs)), key=lambda i: ys[i])
    clusters = []
    current = [order[0]]
    for a, b in zip(order, order[1:]):
        if ys[b] - ys[a] > 0.5:
            clusters.append(current)
            current = []
        current.append(b)
    clusters.append(current)
    big = [med([ys[i] for i in c]) for c in clusters if len(c) >= 8]
    if not big:
        big = [med([ys[i] for i in c]) for c in clusters if len(c) >= 3]
    top_med = max(big) if big else 0.0
    active = set()
    for c in clusters:
        if len(c) >= 3 and top_med - med([ys[i] for i in c]) <= 1.35:
            active.update(c)
    active_times = sorted(ts[i] for i in active)
    seq = sorted(active)
    kept = []
    for k, i in enumerate(seq):
        if 0 < k < len(seq) - 1:
            neigh = med([ys[seq[k - 1]], ys[seq[k + 1]]])
            if abs(ys[i] - neigh) > 0.9:
                continue
        kept.append(i)
    return active_times, [ts[i] for i in kept], [ys[i] for i in kept]


def detect_change(tt, yy):
    width = 2.5
    nbins = int((tt[-1] - tt[0]) / width) + 1
    bins = [[] for _ in range(nbins)]
    for t, v in zip(tt, yy):
        bins[min(int((t - tt[0]) / width), nbins - 1)].append(v)
    wt, wy = [], []
    for k in range(nbins):
        if bins[k]:
            wt.append(tt[0] + (k + 0.5) * width)
            wy.append(pct(bins[k], 0.6))
    W = len(wt)
    env = [pct(wy[max(0, i - 2):i + 3], 0.7) for i in range(W)]
    sw, s2w, se, s2e = [0.0], [0.0], [0.0], [0.0]
    for v in wy:
        sw.append(sw[-1] + v)
        s2w.append(s2w[-1] + v * v)
    for v in env:
        se.append(se[-1] + v)
        s2e.append(s2e[-1] + v * v)

    def sse(a, b, S, S2):
        return S2[b] - S2[a] - (S[b] - S[a]) ** 2 / (b - a) if b > a else 0.0

    splits = [j for j in range(3, W - 4)
              if wt[j] - wt[0] >= 10 and wt[-1] - wt[j] >= 14]
    if not splits:
        return None, None, 0.0
    best = min((sse(0, j, sw, s2w) + sse(j, W, sw, s2w), j) for j in splits)
    j = best[1]
    effect = avg(wy[j:]) - avg(wy[:j])

    triples = sorted(
        (sse(0, j2, se, s2e) + sse(j2, m, se, s2e) + sse(m, W, se, s2e), j2, m)
        for j2 in splits for m in range(j2 + 2, W - 2)
        if wt[-1] - wt[m] >= 4 and wt[m - 1] - wt[j2] <= 32)
    spike = None
    for cand in triples[:6]:
        _, j2, m = cand
        l1, lp, l3 = avg(env[:j2]), avg(env[j2:m]), avg(env[m:])
        if (l3 - l1) > 0.75 * (lp - l1):
            continue
        cut = bisect_left(tt, wt[j2])
        pre = yy[:cut]
        seg = yy[cut:bisect_left(tt, wt[m - 1] + 1e-9)]
        if len(seg) >= 2 and pct(seg, 0.85) - (pct(pre, 0.95) if pre else 0.0) < 0.2:
            continue
        spike = cand
        break
    if spike and spike[0] < sse(0, j, se, s2e) + sse(j, W, se, s2e):
        onset = (wt[spike[1] - 1] + wt[spike[1]]) / 2
        return LABELS[2], onset, avg(env[spike[1]:spike[2]]) - avg(env[:spike[1]])

    jitter = med([abs(x - y) for x, y in zip(wy, wy[1:])])
    if effect < max(0.15, 2.4 * jitter):
        return None, None, 0.0
    if pct(wy[j:], 0.2) - pct(wy[:j], 0.2) < 0.45 * effect:
        return None, None, 0.0
    post = wy[j + 4:]
    k = len(post)
    if k < 3:
        return LABELS[1], (wt[j - 1] + wt[j]) / 2, effect
    thirds = [avg(post[i * k // 3:(i + 1) * k // 3]) for i in range(3)]
    base = pct(wy[:j], 0.3)
    if thirds[2] - thirds[0] > 0.22 * effect and thirds[1] - base >= 0.25 * effect:
        ef = pct(wy[j:], 0.85) - base
        threshold = base + 0.15 * ef
        onset = wt[j]
        for i in range(max(3, j - 10), W):
            if env[i] >= threshold:
                if i > 0 and env[i] > env[i - 1]:
                    frac = (threshold - env[i - 1]) / (env[i] - env[i - 1])
                    onset = wt[i - 1] + frac * (wt[i] - wt[i - 1])
                    onset = min(max(onset, wt[i] - 2.5), wt[i])
                else:
                    onset = wt[i] - 1.25
                break
        return LABELS[0], onset, effect
    return LABELS[1], (wt[j - 1] + wt[j]) / 2, effect


def trailing_spike(tt, yy, active_times):
    n = len(tt)
    for s in range(8, 1, -1):
        pre_y = yy[:n - s]
        tail_y = yy[n - s:]
        if min(tail_y) < pct(pre_y, 0.4) + 0.22:
            continue
        first_tail_t = tt[n - s]
        pos = bisect_left(active_times, first_tail_t)
        last_pre_active = active_times[pos - 1] if pos > 0 else first_tail_t
        tail_span = active_times[-1] - (last_pre_active + first_tail_t) / 2
        if pct(pre_y, 0.95) >= med(tail_y) - 0.06:
            continue
        if tail_span >= 7:
            continue
        return s
    return None


def classify(times, values):
    if not times:
        return dict(INSUFFICIENT)
    active_times, tt, yy = prepare(times, values)
    if len(active_times) < 15 or active_times[-1] - active_times[0] < 14:
        return dict(INSUFFICIENT)
    s = trailing_spike(tt, yy, active_times)
    if s is not None:
        n = len(tt)
        if n - s >= 13:
            label, onset, eff2 = detect_change(tt[:n - s], yy[:n - s])
            if label == LABELS[2] and eff2 < 0.5 * (med(yy[n - s:]) - med(yy[:n - s])):
                label = None
            if label:
                if label == LABELS[0]:
                    onset = detect_change(tt, yy)[1]
                return {"label": label, "onset_time": onset}
        return dict(INSUFFICIENT)
    label, onset, _ = detect_change(tt, yy)
    return {"label": label or LABELS[3], "onset_time": onset if label else None}


if __name__ == "__main__":
    in_dir = os.getenv("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.getenv("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            with open(os.path.join(in_dir, name)) as fh:
                data = json.load(fh)
            try:
                result = classify(data["timestamps"], data["values"])
            except Exception:
                result = dict(INSUFFICIENT)
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                json.dump(result, fh)

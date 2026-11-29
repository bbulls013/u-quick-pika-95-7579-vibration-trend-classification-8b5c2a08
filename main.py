import json, math, os, statistics as st

def med(a):
    return st.median(a)

def mad(a, m=None):
    m = med(a) if m is None else m
    return med([abs(x - m) for x in a])

def rollmed(y, w=5):
    n = len(y); h = w // 2
    return [med(y[max(0, i - h):min(n, i + h + 1)]) for i in range(n)]

def active_mask(t, v):
    # Low inactive floor readings form a cluster far below the active level.
    # Split at the largest multiplicative gap in the sorted values; treat the
    # low cluster as inactive unless it looks like a recurring operating
    # level (short runs, large share) or an early baseline of a big step.
    n = len(v); s = sorted(v)
    gaps = [(s[i + 1] / s[i], i) for i in range(n - 1) if s[i] > 0]
    gaps.sort(reverse=True)
    for ratio, i in gaps:
        if ratio < 4:
            break
        hi, lo = s[i + 1:], s[:i + 1]
        if len(hi) < 5:
            continue
        if med(hi) / med(lo) < 7:
            continue
        thr = s[i]
        low = [j for j in range(n) if v[j] <= thr]
        lowset = set(low); run = mx = 0
        for j in range(n):
            run = run + 1 if j in lowset else 0
            mx = max(mx, run)
        if mx <= 2 and len(low) / n >= 0.25:
            return [True] * n
        hi_idx = [j for j in range(n) if v[j] > thr]
        if low and hi_idx and max(low) < min(hi_idx) and med(hi) / med(lo) < 12:
            if (len(low) >= 6 and t[max(low)] - t[min(low)] >= 10
                    and len(hi_idx) >= 7 and t[max(hi_idx)] - t[min(hi_idx)] >= 14):
                return [True] * n
        return [v[j] > thr for j in range(n)]
    return [True] * n

def onset_walk(ft, rfull, start, thr):
    # Walk back from start while the smoothed series stays above thr; the
    # onset is the midpoint of the first crossing. If start is already at or
    # below thr, scan forward to the crossing instead.
    i = start
    while i > 0 and rfull[i] > thr:
        i -= 1
    if rfull[i] > thr:
        return ft[0]
    if i == start:
        j = start
        while j < len(ft) - 1 and rfull[j] <= thr:
            j += 1
        return (ft[j - 1] + ft[j]) / 2 if j > 0 else ft[0]
    return (ft[i] + ft[i + 1]) / 2

def classify(t, v):
    n = len(t)
    m = active_mask(t, v)
    at = [t[i] for i in range(n) if m[i]]
    av = [v[i] for i in range(n) if m[i]]
    # Rules A and B take precedence regardless of shape.
    if len(at) < 15 or not at or at[-1] - at[0] < 14:
        return "insufficient_data", None
    y = [math.log(max(x, 1e-12)) for x in av]
    # Drop isolated glitches for fitting (they still counted above). A value
    # that recurs in a cluster is an operating level, not a glitch.
    rm = rollmed(y, 5)
    resid = [abs(y[i] - rm[i]) for i in range(len(y))]
    rs = 1.4826 * mad(resid) + 1e-9
    glitch = [resid[i] > max(0.6, 8 * rs) for i in range(len(y))]
    if any(glitch):
        sy = sorted(y); need = max(3, int(0.05 * len(y)))
        for i in range(len(y)):
            if not glitch[i]:
                continue
            lo = 0; hi = len(sy)
            while lo < hi:
                mid = (lo + hi) // 2
                if sy[mid] < y[i] - 0.2: lo = mid + 1
                else: hi = mid
            cnt = 0; j = lo
            while j < len(sy) and sy[j] <= y[i] + 0.2:
                cnt += 1; j += 1
            if cnt >= need:
                glitch[i] = False
    ft = [at[i] for i in range(len(at)) if not glitch[i]]
    fy = [y[i] for i in range(len(y)) if not glitch[i]]
    # Recurring operating levels: if the early segment is bimodal with both
    # levels interleaved in time, track the upper level's baseline.
    fit_t, fit_y = ft, fy
    if len(fy) >= 20:
        cut = ft[0] + 0.4 * (ft[-1] - ft[0])
        early = [i for i in range(len(ft)) if ft[i] <= cut]
        if len(early) >= 12:
            ey = [fy[i] for i in early]
            sy = sorted(ey); c1, c2 = sy[len(ey) // 4], sy[3 * len(ey) // 4]
            g1 = g2 = None
            for _ in range(30):
                g1 = [x for x in ey if abs(x - c1) <= abs(x - c2)]
                g2 = [x for x in ey if abs(x - c1) > abs(x - c2)]
                if not g1 or not g2:
                    break
                nc1, nc2 = med(g1), med(g2)
                if nc1 == c1 and nc2 == c2:
                    break
                c1, c2 = nc1, nc2
            if g1 and g2 and c2 - c1 > math.log(2.0) and len(g1) >= 0.2 * len(ey) and len(g2) >= 0.2 * len(ey):
                thr = (c1 + c2) / 2
                mid = early[len(early) // 2]
                lo_first = sum(1 for i in early if i < mid and fy[i] <= thr)
                lo_second = sum(1 for i in early if i >= mid and fy[i] <= thr)
                hi_first = sum(1 for i in early if i < mid and fy[i] > thr)
                hi_second = sum(1 for i in early if i >= mid and fy[i] > thr)
                if min(lo_first, lo_second, hi_first, hi_second) >= 2:
                    # Track the upper envelope: rolling 85th percentile.
                    env = []
                    for i in range(len(fy)):
                        w = sorted(fy[max(0, i - 3):min(len(fy), i + 4)])
                        env.append(w[int(0.85 * (len(w) - 1))])
                    fit_t, fit_y = ft, env
    # Bin down for the changepoint search so 30000 points stay fast.
    bt, by = fit_t, fit_y
    if len(bt) > 500:
        bs = math.ceil(len(bt) / 500); bt2 = []; by2 = []
        for i in range(0, len(bt), bs):
            bt2.append(med(bt[i:i + bs])); by2.append(med(by[i:i + bs]))
        bt, by = bt2, by2
    B = len(bt)
    diffs = [by[i + 1] - by[i] for i in range(B - 1)]
    sigma = max(1.4826 * mad(diffs) / math.sqrt(2), 0.01) if diffs else 0.05
    rfull = rollmed(fit_y, 5)
    # Spike: a clear peak with recovery toward the earlier baseline.
    rb = rollmed(by, 5)
    p = max(range(B), key=lambda i: rb[i]); peak = rb[p]
    pre_pts = [fit_y[i] for i in range(len(fit_y)) if fit_t[i] < bt[p] - 2]
    pre_ts = [fit_t[i] for i in range(len(fit_y)) if fit_t[i] < bt[p] - 2]
    if len(pre_pts) >= 6 and pre_ts[-1] - pre_ts[0] >= 10:
        base = med(pre_pts)
        if peak - base > max(0.15, 5 * sigma):
            elev = [i for i in range(len(fit_y)) if rfull[i] > base + 0.5 * (peak - base)]
            last14 = [fit_y[i] for i in range(len(fit_y)) if fit_t[i] >= fit_t[-1] - 14]
            rec = (med(last14) - base) / (peak - base) if last14 else 1
            post_elev = [i for i in range(len(fit_y)) if elev and fit_t[i] >= fit_t[elev[0]]]
            if (elev and len(elev) >= 3 and fit_t[elev[-1]] - fit_t[elev[0]] >= 2.5
                    and rec < 0.45 and len(post_elev) >= 7 and fit_t[-1] - fit_t[elev[0]] >= 14):
                nsig = 1.4826 * mad(pre_pts)
                thr = base + max(1.8 * nsig, 0.12 * (peak - base), 0.03)
                start = min(range(len(fit_t)), key=lambda i: abs(fit_t[i] - bt[p]))
                return "spike_recovery", onset_walk(fit_t, rfull, start, thr)
    # Level shift: L1 two-segment changepoint under the confirmed-change
    # span requirements (pre spans 10+ days, post spans 14+ days).
    best = None
    for k in range(1, B):
        if k < 3 or B - k < 4:
            continue
        if bt[k - 1] - bt[0] < 10 or bt[-1] - bt[k] < 14:
            continue
        mp = med(by[:k]); mq = med(by[k:])
        cost = sum(abs(x - mp) for x in by[:k]) + sum(abs(x - mq) for x in by[k:])
        if best is None or cost < best[0]:
            best = (cost, k, mp, mq)
    if best:
        _, k, mp, mq = best; d = mq - mp
        if d > max(0.12, 4 * sigma * math.sqrt(1 / k + 1 / (B - k))):
            post = by[k:]
            third = max(1, len(post) // 3)
            rise = med(post[-third:]) - med(post[:third])
            last_med = med(post[-third:])
            label = "sustained_rise" if rise > max(0.12, 0.3 * max(last_med - mp, 0.01)) else "step_stable"
            pre_fit = [i for i in range(len(fit_t)) if fit_t[i] < bt[k]]
            half = pre_fit[:max(6, len(pre_fit) // 2)]
            base = med([fit_y[i] for i in half]); nsig = 1.4826 * mad([fit_y[i] for i in half])
            start = pre_fit[-1] if pre_fit else 0
            if label == "sustained_rise":
                target = med([fit_y[i] for i in range(len(fit_y)) if fit_t[i] >= fit_t[-1] - 14])
                thr = base + max(1.2 * nsig, 0.05 * (target - base), 0.03)
                on = onset_walk(fit_t, rfull, start, thr)
                return label, min(max(on, t[0]), t[-1])
            return label, (bt[k - 1] + bt[k]) / 2
    # Rule C: a clear upward departure only at the very end, 2-5 elevated
    # readings spanning under 7 days from the departure midpoint.
    if len(ft) >= 17:
        base = med(fy[:-6]); thr = base + max(4 * sigma, 0.18)
        cnt = 0; i = len(fy) - 1
        while i >= 0 and fy[i] > thr:
            cnt += 1; i -= 1
        if 2 <= cnt <= 5:
            first_elev_t = ft[len(ft) - cnt]
            pre_ts = [x for x in at if x < first_elev_t]
            if pre_ts and at[-1] - (pre_ts[-1] + first_elev_t) / 2 < 7:
                tail = fy[len(fy) - cnt:]
                decaying = tail[-1] < tail[0] - 2 * sigma
                earlier = rollmed(fy[:len(fy) - cnt], 5)
                seen_high = bool(earlier) and max(earlier) >= med(tail) - 2 * sigma
                if not decaying and not seen_high:
                    return "insufficient_data", None
    return "no_change", None

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.loads(f.read().strip())
        label, onset = classify(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")

if __name__ == "__main__":
    main()

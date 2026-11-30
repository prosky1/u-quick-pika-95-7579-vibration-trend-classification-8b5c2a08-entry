import json, math, os, statistics as st

def med(a):
    return st.median(a) if a else 0.0

def mad_sigma(a):
    if len(a) < 3:
        return 0.1
    m = st.median(a)
    return 1.4826 * st.median([abs(x - m) for x in a]) + 1e-9

def split_floor(t, v):
    # inactive floor = tight low cluster in log space (Otsu split, accepted
    # only when the low cluster is tight and well separated from the rest)
    lv = sorted(math.log(x) for x in v if x > 0)
    n = len(lv)
    if n < 8:
        return None
    csum = [0.0]
    for x in lv:
        csum.append(csum[-1] + x)
    total = csum[n]
    best_i, best_score = -1, 0.0
    for i in range(3, n - 3):
        w0 = i / n; w1 = 1 - w0
        m0 = csum[i] / i; m1 = (total - csum[i]) / (n - i)
        score = w0 * w1 * (m1 - m0) ** 2
        if score > best_score:
            best_score, best_i = score, i
    if best_i < 0:
        return None
    lo = lv[:best_i]; hi = lv[best_i:]
    sep = med(hi) - med(lo)
    sig_lo = mad_sigma(lo)
    thr = math.exp(0.5 * (lv[best_i - 1] + lv[best_i]))
    # a genuine inactive floor is either far below the active level with a
    # tight cluster, or an interleaved low regime present throughout the
    # timeline; a mere pre-step/pre-spike baseline is neither
    if sep > 1.6 and sig_lo < 0.2:
        return thr
    if sep > 0.9 and sig_lo < 0.12:
        share = best_i / n
        span = t[-1] - t[0]
        late_low = any(v[i] <= thr for i in range(len(v)) if t[i] > t[0] + 0.66 * span)
        if 0.12 <= share <= 0.62 and late_low:
            return thr
    return None

def deglitch(t, lv):
    # drop isolated points far from both neighbours (log space)
    n = len(lv)
    if n < 5:
        return t, lv
    keep = [True] * n
    for i in range(n):
        neigh = []
        if i > 0:
            neigh.append(lv[i - 1])
        if i < n - 1:
            neigh.append(lv[i + 1])
        if neigh and abs(lv[i] - med(neigh)) > 0.9:
            # isolated only if neighbours agree with each other / local level
            lo = max(0, i - 2); hi = min(n, i + 3)
            loc = [lv[j] for j in range(lo, hi) if j != i]
            if abs(lv[i] - med(loc)) > 0.9:
                keep[i] = False
    return [t[i] for i in range(n) if keep[i]], [lv[i] for i in range(n) if keep[i]]

def classify(t, v):
    n = len(v)
    if n == 0:
        return "insufficient_data", None
    thr = split_floor(t, v)
    if thr is None:
        at, av = list(t), list(v)
    else:
        at = [t[i] for i in range(n) if v[i] > thr]
        av = [v[i] for i in range(n) if v[i] > thr]
    # Rules A and B on active readings (glitches included)
    if len(av) < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14:
        return "insufficient_data", None
    lv = [math.log(x) for x in av]
    dt, dl = deglitch(at, lv)
    m = len(dl)
    if m < 15:
        dt, dl, m = at, lv, len(lv)

    # baseline from the earliest stretch (at least 6 readings / 10 days when possible)
    pre_n = max(6, min(m // 3, 40))
    base = med(dl[:pre_n])
    sig = mad_sigma(dl[:pre_n])
    sig = max(sig, 0.04)

    # spike scan: a contiguous multi-reading, multi-day elevated run that
    # later recovers toward the baseline
    sp = find_spike(dt, dl, base, sig)
    if sp is not None:
        return "spike_recovery", sp

    # change-point scan on log values (means for speed, verified by medians)
    # candidate split k: pre = dl[:k], post = dl[k:]
    best = None  # (score, k, pre_med, post_med)
    csum = [0.0]
    for x in dl:
        csum.append(csum[-1] + x)
    total = csum[m]
    step = 1 if m <= 4000 else max(1, m // 2000)
    for k in range(6, m - 6, step):
        if dt[k - 1] - dt[0] < 10:  # pre-onset span at least 10 days
            continue
        if dt[-1] - dt[k] < 14:     # post-onset span at least 14 days
            continue
        pre_mean = csum[k] / k
        post_mean = (total - csum[k]) / (m - k)
        shift = post_mean - pre_mean
        if shift <= 0:
            continue
        # t-like score
        score = shift * math.sqrt(min(k, m - k))
        if best is None or score > best[0]:
            best = (score, k)
    if best is not None:
        k = best[1]
        pre_med = med(dl[:k]); post_med = med(dl[k:])
        shift = post_med - pre_med
        sig_pre = max(mad_sigma(dl[:k]), 0.04)
        # significance: median shift must clear noise and an absolute floor
        if shift > max(0.12, 3.0 * sig_pre):
            return shape_label(dt, dl, k, pre_med, sig_pre)
    # no confirmed change: check rule C (departure only at the very end)
    c = rule_c(at, av, dt, dl, base, sig)
    if c:
        return "insufficient_data", None
    return "no_change", None

def find_spike(dt, dl, base, sig):
    m = len(dl)
    level = base + max(0.35, 3.0 * sig)
    # late level: median of last third
    late = med(dl[2 * m // 3:])
    i = 0
    while i < m:
        if dl[i] > level:
            j = i
            while j < m and dl[j] > level:
                j += 1
            run = dl[i:j]
            if len(run) >= 3 and dt[j - 1] - dt[i] >= 1.0:
                peak = med(run)
                # recovery: readings after the run return near baseline
                after = dl[j:]
                if len(after) >= 3:
                    rec = med(after)
                    if rec - base < 0.5 * (peak - base) and late - base < 0.6 * (peak - base):
                        # confirmed-change framing: >=6 readings before onset
                        # spanning >=10 days, >=7 at/after spanning >=14 days
                        if i >= 6 and dt[i - 1] - dt[0] >= 10 and m - i >= 7 and dt[-1] - dt[i] >= 14:
                            return dt[i]
            i = j
        else:
            i += 1
    return None

def shape_label(dt, dl, k, base, sig):
    post_t, post = dt[k:], dl[k:]
    # onset uses the earliest-stretch baseline, not the whole pre segment
    early = dl[:max(6, min(len(dl) // 3, 40))]
    onset = find_onset(dt, dl, k, med(early), max(mad_sigma(early), 0.04))
    # thirds of the post segment by count
    p = len(post)
    a = med(post[:max(1, p // 3)])
    b = med(post[p // 3: max(p // 3 + 1, 2 * p // 3)])
    c = med(post[2 * p // 3:])
    peak = max(a, b, c)
    excursion = peak - base
    recovered = peak - c
    if excursion > 0 and recovered > 0.5 * excursion and c - base < 0.6 * excursion:
        return "spike_recovery", onset
    # rising through the end?
    if c - b > max(0.12, 2.0 * sig) and c - a > max(0.18, 2.5 * sig):
        return "sustained_rise", onset
    # also: strong monotone trend across post segment
    if trend_slope(post_t, post) * (post_t[-1] - post_t[0]) > max(0.35, 3.0 * sig) and c > a:
        return "sustained_rise", onset
    return "step_stable", onset

def trend_slope(t, y):
    n = len(t)
    if n < 3 or t[-1] == t[0]:
        return 0.0
    # Theil-Sen on a subsample for speed
    idx = list(range(n))
    if n > 60:
        idx = [round(i * (n - 1) / 59) for i in range(60)]
    slopes = []
    for ii in range(len(idx)):
        for jj in range(ii + 1, len(idx)):
            i, j = idx[ii], idx[jj]
            if t[j] > t[i]:
                slopes.append((y[j] - y[i]) / (t[j] - t[i]))
    return med(slopes) if slopes else 0.0

def find_onset(dt, dl, k, base, sig):
    # walk back from split k on a 3-reading rolling median to the first
    # reading whose local level departs the baseline
    post_med = med(dl[k:])
    level = base + max(0.06 * (post_med - base), 1.2 * sig)
    sm = []
    for i in range(len(dl)):
        lo = max(0, i - 1); hi = min(len(dl), i + 2)
        sm.append(med(dl[lo:hi]))
    i = k
    while i > 0 and sm[i - 1] > level:
        i -= 1
    return dt[min(i, len(dt) - 1)]

def rule_c(at, av, dt, dl, base, sig):
    # clear upward departure only at the very end: 2..5 elevated active
    # readings after excluding glitches, and the 7-day midpoint condition
    if len(dl) < 8:
        return False
    level = base + max(0.35, 3.0 * sig)
    # count elevated readings in the tail (deglitched series)
    tail = 0
    for x in reversed(dl):
        if x > level:
            tail += 1
        else:
            break
    if not (2 <= tail <= 5):
        return False
    first_elev_t = dt[len(dt) - tail]
    last_pre_t = dt[len(dt) - tail - 1] if len(dt) - tail - 1 >= 0 else dt[0]
    # use full active timestamps (glitches kept) for the time calculation
    last_active_t = at[-1]
    mid = 0.5 * (last_pre_t + first_elev_t)
    if last_active_t - mid >= 7:
        return False
    # restart transient guard: tail decaying back toward baseline after a gap
    tail_vals = dl[len(dl) - tail:]
    if tail >= 3 and tail_vals[-1] < tail_vals[0] - max(0.3, 2 * sig):
        return False
    return True

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outdir, exist_ok=True)
    for name in sorted(os.listdir(indir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(indir, name), encoding="utf-8") as f:
            d = json.load(f)
        t = [float(x) for x in d["timestamps"]]
        v = [float(x) for x in d["values"]]
        label, onset = classify(t, v)
        if label in ("no_change", "insufficient_data"):
            onset = None
        elif onset is None:
            onset = t[len(t) // 2]
        onset = None if onset is None else min(max(float(onset), t[0]), t[-1])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(outdir, name[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")

if __name__ == "__main__":
    main()

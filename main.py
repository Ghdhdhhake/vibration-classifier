"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input) and
writes one JSON line {"label": ..., "onset_time": ...} per case to
MAKEFUN_OUTPUT_DIR (default /output), using the same file stem.

Python 3.13 standard library only. No network, no files outside the repo.

Method (all in log-amplitude space):
  1. Separate low "floor" readings (inactive periods log a near-zero floor)
     from active readings with an Otsu split on the log-values, guarded by
     time-interleaving / density / absolute-level checks so a genuine step
     is never mistaken for floor.
  2. Flag isolated low/high outliers against their temporal neighbours
     (glitches); many low dips mean interleaved floor readings instead.
  3. Remove restart transients: brief decaying elevations at the start of
     an active period after a gap.
  4. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data.
  5. Compare the start, end and peak levels of a rolling-median level
     curve. A peak that recovers is a spike; an end level far above the
     start is a rise or a step (told apart by whether the level is still
     climbing well after the change); anything else is no change.
  6. A change is only claimed when confirmed (>= 6 pre-onset readings
     spanning >= 10 days, >= 7 post-onset readings spanning >= 14 days).
     A clear departure only at the very end with 2-5 elevated readings
     is insufficient_data (rule C). A departure that fails confirmation
     while the series ends at baseline is no change.
"""

import json
import math
import os
import sys

import json, math

def median(a):
    a = sorted(a); n = len(a)
    if n == 0: return 0.0
    return a[n//2] if n % 2 else 0.5*(a[n//2-1]+a[n//2])

def pct(a, q):
    a = sorted(a); n = len(a)
    if n == 0: return 0.0
    i = q*(n-1)
    lo = int(i); hi = min(n-1, lo+1); f = i-lo
    return a[lo]*(1-f)+a[hi]*f

def classify(t, v):
    n = len(t)
    if n == 0: return ("insufficient_data", None)
    order = sorted(range(n), key=lambda i: t[i])
    t = [t[i] for i in order]; v = [v[i] for i in order]
    # ---- Stage 1: global floor detection ----
    u = sorted(v)
    floor = [False]*n
    split_idx = None; split_ratio = None
    if n >= 6:
        # Otsu split on log-values among candidate gaps >= 1.5x below the 75th pct
        lu = [math.log(x) for x in u]
        p75 = pct(u, 0.75)
        # prefix sums for Otsu
        pref = [0.0]; 
        for x in lu: pref.append(pref[-1]+x)
        total = pref[n]
        best = None
        for i in range(n-1):
            if u[i] <= 0 or u[i+1] < 1.5*u[i] or u[i+1] > p75:
                continue
            w0 = i+1; w1 = n-w0
            m0 = pref[w0]/w0; m1 = (total-pref[w0])/w1
            score = w0*w1*(m0-m1)*(m0-m1)
            if best is None or score > best[0]:
                best = (score, i, u[i+1]/u[i])
        if best is not None:
            split_idx = best[1]; split_ratio = best[2]
    if split_idx is not None:
        fmax = u[split_idx]
        lower = [i for i in range(n) if v[i] <= fmax]
        upper = [i for i in range(n) if v[i] > fmax]
        if len(lower) >= 3 and len(upper) >= 3:
            lt = [t[i] for i in lower]; ut = [t[i] for i in upper]
            lt_max = max(lt); ut_min = min(ut)
            n_up_before = sum(1 for x in ut if x < lt_max)
            n_low_after = sum(1 for x in lt if x > ut_min)
            interleave = n_up_before >= 2 and n_low_after >= 2
            if split_ratio < 2.0 and fmax > 0.25:
                is_floor = False
            elif interleave:
                is_floor = True
            else:
                span_l = max(lt)-min(lt) if len(lt) > 1 else 0.0
                span_u = max(ut)-min(ut) if len(ut) > 1 else 0.0
                dens_l = len(lt)/span_l if span_l > 0 else 1e9
                dens_u = len(ut)/span_u if span_u > 0 else 1e9
                is_floor = (fmax <= 0.25) or (dens_l < 0.3*dens_u)
            if is_floor:
                for i in lower: floor[i] = True
    # ---- Stage 2: iterated local dip test ----
    idx = [i for i in range(n) if not floor[i]]
    low_out = [False]*n; high_out = [False]*n
    for _pass in range(3):
        cand = [i for i in idx if not low_out[i] and not high_out[i]]
        changed = False
        for k, i in enumerate(cand):
            before = [v[cand[j]] for j in range(max(0, k-5), k)]
            after = [v[cand[j]] for j in range(k+1, min(len(cand), k+6))]
            refs_lo = []; refs_hi = []
            if before: refs_lo.append(median(before)); refs_hi.append(median(before))
            if after: refs_lo.append(median(after)); refs_hi.append(median(after))
            if refs_lo:
                if v[i] < 0.45*min(refs_lo):
                    low_out[i] = True; changed = True
                elif v[i] > 2.5*max(refs_hi):
                    # a high glitch is isolated: both neighbours much lower
                    prev_v = v[cand[k-1]] if k > 0 else None
                    next_v = v[cand[k+1]] if k+1 < len(cand) else None
                    iso = True
                    if prev_v is not None and prev_v > 0.6*v[i]: iso = False
                    if next_v is not None and next_v > 0.6*v[i]: iso = False
                    if iso:
                        high_out[i] = True; changed = True
        if not changed: break
    n_low = sum(low_out); n_high = sum(high_out)
    low_as_floor = n_low >= 8 and n_low >= 0.10*len(idx)
    glitch = [False]*n
    for i in idx:
        if high_out[i]: glitch[i] = True
        elif low_out[i] and not low_as_floor: glitch[i] = True
        elif low_out[i] and low_as_floor: floor[i] = True
    active = [i for i in range(n) if not floor[i]]
    if len(active) < 15: return ("insufficient_data", None)
    ta = [t[i] for i in active]
    if ta[-1]-ta[0] < 14.0: return ("insufficient_data", None)
    clean = [i for i in active if not glitch[i]]
    if len(clean) < 10: return ("insufficient_data", None)
    tc = [t[i] for i in clean]
    y = [math.log(v[i]) for i in clean]
    m = len(y)
    # ---- Stage 3: restart transient removal ----
    # a period starts at series start or after a gap > 5 days in clean times
    transient = [False]*m
    for k in range(m):
        if k < 5 or tc[k]-tc[k-1] > 5.0:
            # look at readings after the first 3
            base_vals = y[k+3:k+11]
            if len(base_vals) >= 4:
                base = median(base_vals)
                if y[k] > base + math.log(1.35):
                    # a transient decays: first-3 median clearly above next-3 median
                    # (log space: compare by difference, not ratio)
                    nxt = y[k+3:k+6]
                    if len(nxt) >= 2 and median(y[k:k+3]) - median(nxt) > math.log(1.2):
                        j = k
                        while j < min(m, k+4) and y[j] > base + math.log(1.25):
                            transient[j] = True; j += 1
    if any(transient):
        keep = [k for k in range(m) if not transient[k]]
        tc = [tc[k] for k in keep]; y = [y[k] for k in keep]; m = len(y)
    if m < 10: return ("insufficient_data", None)
    # ---- smoothed level ----
    w = 9 if m >= 27 else (7 if m >= 14 else 5)
    half = w//2
    sm = [median(y[max(0,k-half):min(m,k+half+1)]) for k in range(m)]
    w5 = 5 if m >= 15 else 3
    h5 = w5//2
    sm5 = [median(y[max(0,k-h5):min(m,k+h5+1)]) for k in range(m)]
    # sm3: a sharper level curve, so a spike only 3 readings wide survives
    sm3 = [median(y[max(0,k-1):min(m,k+2)]) for k in range(m)]
    res = sorted(abs(y[k]-sm[k]) for k in range(m))
    sigma = max(1.4826*res[m//2], 0.02)
    q40 = max(6, int(0.40*m))
    Lstart = pct(sm[:q40], 0.25)
    Lend = median(sm[-max(6, m//4):])
    P = max(max(sm5), max(sm3)) if m else max(y)
    D_end = Lend - Lstart; D_peak = P - Lstart
    sig_eff = sigma/math.sqrt(w)
    T = max(0.12, 5.0*sig_eff)
    def sustained_cross(level):
        for k in range(m):
            if sm[k] >= level:
                nxt = sm[k:min(m, k+7)]
                if len(nxt) >= 3 and median(nxt) >= level:
                    return k
        return None
    def first_cross(level):
        for k in range(m):
            if sm[k] >= level: return k
        return None
    def final_cross(level):
        # last index where the 5-reading median of sm is below level; onset is
        # the first sm >= level after it (final sustained departure)
        k_last = None
        for k in range(m):
            win = sm[max(0, k-2):min(m, k+3)]
            if median(win) < level:
                k_last = k
        if k_last is None: return 0
        for k in range(k_last+1, m):
            if sm[k] >= level: return k
        return None
    def slope_onset(anchor):
        # first window near `anchor` (a level-crossing index) whose local slope of
        # sm exceeds 40% of the max local slope, sustained over the next windows
        W = 6
        if m < W + 5 or anchor is None: return None
        slopes = []
        for k in range(m - W + 1):
            xs = tc[k:k+W]; ys = sm[k:k+W]
            mx = sum(xs)/W; my = sum(ys)/W
            sxx = sum((x-mx)**2 for x in xs)
            sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
            slopes.append(sxy/sxx if sxx > 0 else 0.0)
        if not slopes: return None
        ss = [median(slopes[max(0, k-2):min(len(slopes), k+3)]) for k in range(len(slopes))]
        mx = max(ss)
        if mx <= 0: return None
        thr = 0.4*mx
        lo = max(0, anchor-20); hi = min(len(ss), anchor+6)
        for k in range(lo, hi):
            if ss[k] > thr:
                nxt = ss[k:min(len(ss), k+5)]
                if len(nxt) >= 3 and median(nxt) > 0.3*mx:
                    return k
        return None
    def midpoint(level, ko):
        if ko is None: return tc[0]
        a = None
        for k in range(ko-1, -1, -1):
            if sm[k] < level: a = tc[k]; break
        return 0.5*(a+tc[ko]) if a is not None else tc[ko]
    def midpoint3(level, ko):
        # same midpoint, but on the sharper sm3 curve: for a spike the
        # 9-reading smoother lags the leading edge and pulls the onset early
        if ko is None: return tc[0]
        a = None
        for k in range(ko-1, -1, -1):
            if sm3[k] < level: a = tc[k]; break
        return 0.5*(a+tc[ko]) if a is not None else tc[ko]
    def confirmed(onset):
        pre = [i for i in active if t[i] < onset-1e-9]
        post = [k for k in range(m) if tc[k] >= onset-1e-9]
        pre_span = (t[pre[-1]]-ta[0]) if pre else 0.0
        post_span = (ta[-1]-onset) if post else 0.0
        return (len(pre) >= 6 and pre_span >= 10.0 and len(post) >= 7 and post_span >= 14.0), len(pre), pre_span, len(post), post_span
    # ---- rule C tail check (only when no big change) ----
    def tail_rule_c():
        # last index where the raw value is at baseline (short tails do not move sm)
        lvl = Lstart + max(T, 0.15)
        kbase = None
        for k in range(m-1, -1, -1):
            if y[k] < lvl: kbase = k; break
        if kbase is None: return False
        tail = [k for k in range(kbase+1, m)]
        if not (2 <= len(tail) <= 5): return False
        # all tail readings elevated?
        if not all(y[k] > Lstart + T for k in tail): return False
        # decaying tail -> restart transient, not C
        if len(tail) >= 2 and y[tail[-1]] < y[tail[0]] - 0.10: return False
        # return to an earlier high regime? compare tail level to max pre-tail level
        pre_max = max(sm[:kbase+1]) if kbase >= 0 else Lstart
        tail_med = median([y[k] for k in tail])
        if tail_med < pre_max + 0.15: return False
        # C time condition: last active - midpoint(last pre-departure active, first elevated tail) < 7
        first_tail_t = tc[tail[0]]
        pre_dep = [i for i in active if t[i] < first_tail_t-1e-9]
        if not pre_dep: return False
        mid = 0.5*(t[pre_dep[-1]] + first_tail_t)
        if ta[-1] - mid >= 7.0: return False
        return True
    if D_peak < T and D_end < T:
        if tail_rule_c(): return ("insufficient_data", None)
        return ("no_change", None)
    # ---- spike? ----
    label = None; onset = None
    if D_peak >= max(T, 0.20) and D_end < 0.7*D_peak:
        lvl = Lstart + 0.4*D_peak
        best = (0.0, 0, 0, 0); k = 0
        while k < m:
            if sm3[k] >= lvl:
                j = k
                while j+1 < m and sm3[j+1] >= lvl: j += 1
                elev = median(sm3[k:j+1]) - Lstart
                score = elev*(j-k+1)
                if score > best[0]: best = (score, j-k+1, k, j)
                k = j+1
            else: k += 1
        _, cnt, k0, k1 = best
        span_elev = tc[k1]-tc[k0] if cnt > 0 else 0.0
        recovered = False
        if cnt > 0:
            after = [sm3[k] for k in range(k1+1, m)]
            rec = [x for x in after if x < Lstart + 0.5*D_peak]
            recovered = len(rec) >= 5
        if cnt >= 3 and span_elev >= 1.0 and recovered:
            lvl_o = Lstart + 0.3*D_peak
            ko = None
            for k in range(m):
                if sm3[k] >= lvl_o and median(sm3[k:min(m, k+7)]) >= lvl_o:
                    ko = k; break
            label = "spike_recovery"; onset = midpoint3(lvl_o, ko)
    # ---- rise vs step ----
    if label is None and D_end >= T:
        # level at 25% of the way from onset-region to end vs Lend
        lvl_o = Lstart + 0.5*D_end
        ko = final_cross(lvl_o)
        if ko is None: ko = sustained_cross(lvl_o)
        dep_t = tc[ko] if ko is not None else tc[0]
        # discriminator anchor: the low (0.15) crossing = where the rise begins
        ko_r = final_cross(Lstart + 0.15*D_end)
        if ko_r is None: ko_r = ko
        dep_r = tc[ko_r]
        # return to an earlier high regime? end level seen before onset
        pre_vals = [sm[k] for k in range(m) if tc[k] < dep_t-3.0]
        pre_p90 = pct(pre_vals, 0.90) if len(pre_vals) >= 10 else Lstart
        if Lend < pre_p90 + max(0.05, 0.15*D_end):
            if tail_rule_c(): return ("insufficient_data", None)
            return ("no_change", None)
        t_mid = dep_r + 0.35*(tc[-1]-dep_r)
        # median sm in window around t_mid
        near = [sm[k] for k in range(m) if abs(tc[k]-t_mid) <= max(3.0, 0.05*(tc[-1]-tc[0]))]
        lvl_mid = median(near) if near else sm[-1]
        # post-onset slope test over readings after t_mid
        slope_rise = False
        post_idx = [k for k in range(m) if tc[k] >= t_mid]
        if len(post_idx) >= 8:
            xs = [tc[k] for k in post_idx]; ys = [sm[k] for k in post_idx]
            mx = sum(xs)/len(xs); my = sum(ys)/len(ys)
            sxx = sum((x-mx)**2 for x in xs); sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
            if sxx > 0:
                slope = sxy/sxx
                resid = [y-(my+slope*(x-mx)) for x, y in zip(xs, ys)]
                s2 = sum(r*r for r in resid)/max(1, len(xs)-2)
                se = math.sqrt(s2/sxx) if sxx > 0 else 1e9
                tot = slope*(xs[-1]-xs[0])
                if se > 0 and slope/se > 3.5 and tot > 0.05*D_end:
                    slope_rise = True
        if Lend - lvl_mid > max(0.15*D_end, 0.08) or slope_rise:
            lvl_o2 = Lstart + 0.25*D_end
            ko2 = final_cross(lvl_o2)
            if ko2 is None: ko2 = sustained_cross(lvl_o2)
            ksl = slope_onset(ko2)
            lvl_o15 = Lstart + 0.15*D_end
            ko15 = final_cross(lvl_o15)
            if ko15 is None: ko15 = sustained_cross(lvl_o15)
            lvl_onset = midpoint(lvl_o15, ko15)
            if ksl is not None:
                label = "sustained_rise"; onset = 0.5*(tc[ksl] + lvl_onset)
            else:
                label = "sustained_rise"; onset = lvl_onset
        else:
            label = "step_stable"; onset = midpoint(lvl_o, ko)
    if label is None:
        if tail_rule_c(): return ("insufficient_data", None)
        return ("no_change", None)
    ok, npre, pres, npost, posts = confirmed(onset)
    if not ok:
        if D_end < T:
            return ("no_change", None)
        if tail_rule_c(): return ("insufficient_data", None)
        return ("insufficient_data", None)
    return (label, round(onset, 4))



def _clean_inputs(timestamps, values):
    """Return sorted (t, v) lists of finite, positive readings."""
    pairs = []
    for t, v in zip(timestamps, values):
        try:
            tf = float(t)
            vf = float(v)
        except (TypeError, ValueError):
            continue
        if math.isfinite(tf) and math.isfinite(vf) and vf > 0.0:
            pairs.append((tf, vf))
    pairs.sort(key=lambda p: p[0])
    return [p[0] for p in pairs], [p[1] for p in pairs]


def solve_one(data):
    try:
        timestamps = data.get("timestamps", [])
        values = data.get("values", [])
    except AttributeError:
        return {"label": "insufficient_data", "onset_time": None}
    t, v = _clean_inputs(timestamps, values)
    if len(t) < 4:
        return {"label": "insufficient_data", "onset_time": None}
    try:
        label, onset = classify(t, v)
    except Exception:
        return {"label": "insufficient_data", "onset_time": None}
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not math.isfinite(onset):
            return {"label": "insufficient_data", "onset_time": None}
        onset = min(max(onset, t[0]), t[-1])
        return {"label": label, "onset_time": round(float(onset), 4)}
    return {"label": label, "onset_time": None}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    if os.path.isfile(in_dir):
        jobs = [(in_dir, os.path.join(out_dir, os.path.splitext(os.path.basename(in_dir))[0] + ".out"))]
    else:
        try:
            names = sorted(os.listdir(in_dir))
        except OSError:
            names = []
        jobs = []
        for name in names:
            if name.endswith(".in"):
                jobs.append((os.path.join(in_dir, name),
                             os.path.join(out_dir, name[:-3] + ".out")))
    for in_path, out_path in jobs:
        result = {"label": "insufficient_data", "onset_time": None}
        try:
            with open(in_path, "r", encoding="utf-8") as fh:
                text = fh.read().strip()
            if text:
                data = json.loads(text)
                result = solve_one(data)
        except Exception:
            result = {"label": "insufficient_data", "onset_time": None}
        try:
            with open(out_path, "w", encoding="utf-8") as fh:
                fh.write(json.dumps(result) + "\n")
        except OSError:
            pass


if __name__ == "__main__":
    main()

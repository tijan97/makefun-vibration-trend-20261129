import json, math, os

def med(a):
    a = sorted(a); n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])

def classify(t, v):
    n = len(t)
    y = [math.log10(x) for x in v]
    act = list(range(n))
    for _ in range(3):  # strip interleaved low floor readings
        ys = sorted(y[i] for i in act); m = len(ys)
        if m < 6:
            break
        bi, bg = -1, 0.0
        for i in range(m - 1):
            g = ys[i + 1] - ys[i]
            if g > bg:
                bg, bi = g, i
        if bg <= 0.15 or bi < 1 or m - 1 - bi < 2:
            break
        th = 0.5 * (ys[bi] + ys[bi + 1])
        lo = [i for i in act if y[i] <= th]
        hi = [i for i in act if y[i] > th]
        if len(lo) < 2 or len(hi) < 3:
            break
        l0, l1 = t[lo[0]], t[lo[-1]]
        h0, h1 = t[hi[0]], t[hi[-1]]
        ov = min(l1, h1) - max(l0, h0)
        tot = t[act[-1]] - t[act[0]]
        hs = h1 - h0
        md = med([y[i] for i in hi]) - med([y[i] for i in lo])
        if (ov / max(l1 - l0, 1e-9) > 0.5 and md > 0.45) or (bg > 0.7 and hs < 0.35 * tot and md > 0.7) or \
           (bg > 0.7 and len(lo) > 2 * len(hi) and md > 1.0):
            act = hi
        else:
            break
    # rules A / B (glitches count, floor excluded)
    if len(act) < 15 or t[act[-1]] - t[act[0]] < 14:
        return "insufficient_data", None
    # drop isolated glitches (deviate from both neighbours, neighbours agree)
    keep = []
    for p, i in enumerate(act):
        pv = [y[j] for j in act[max(0, p - 3):p]]
        nx = [y[j] for j in act[p + 1:p + 4]]
        g = False
        if pv and nx:
            a, b = med(pv), med(nx)
            g = abs(y[i] - a) > 0.35 and abs(y[i] - b) > 0.35 and abs(a - b) < 0.2
        elif pv:
            g = abs(y[i] - med(pv)) > 0.5
        elif nx:
            g = abs(y[i] - med(nx)) > 0.5
        if not g:
            keep.append(i)
    if len(keep) < 10:
        keep = act
    ta = [t[i] for i in keep]; ya = [y[i] for i in keep]
    nc = len(ta)
    d = [ya[i + 1] - ya[i] for i in range(nc - 1)]
    md = med(d) if d else 0.0
    s = max(0.005, min(0.5, 1.4826 * med([abs(x - md) for x in d]) / math.sqrt(2))) if d else 0.02
    # bins (equal counts)
    nb = min(60, max(10, nc // 4))
    bi = [round(k * nc / nb) for k in range(nb + 1)]
    bi = sorted(set(bi))
    nb = len(bi) - 1
    T = [med(ta[bi[j]:bi[j + 1]]) for j in range(nb)]
    L = [med(ya[bi[j]:bi[j + 1]]) for j in range(nb)]
    W = [bi[j + 1] - bi[j] for j in range(nb)]
    # prefix sums for weighted SSE (const / linear)
    def pref(arr):
        r = [0.0]
        for x in arr:
            r.append(r[-1] + x)
        return r
    Sw = pref([float(w) for w in W])
    SwT = pref([W[j] * T[j] for j in range(nb)])
    SwT2 = pref([W[j] * T[j] * T[j] for j in range(nb)])
    SwL = pref([W[j] * L[j] for j in range(nb)])
    SwTL = pref([W[j] * T[j] * L[j] for j in range(nb)])
    SwL2 = pref([W[j] * L[j] * L[j] for j in range(nb)])
    def ssec(a, b):
        w = Sw[b] - Sw[a]
        if w <= 0:
            return 0.0
        return max(0.0, (SwL2[b] - SwL2[a]) - (SwL[b] - SwL[a]) ** 2 / w)
    def ssel(a, b):
        w = Sw[b] - Sw[a]
        if w <= 0:
            return 0.0
        st, st2 = SwT[b] - SwT[a], SwT2[b] - SwT2[a]
        sl, stl = SwL[b] - SwL[a], SwTL[b] - SwTL[a]
        den = w * st2 - st * st
        if abs(den) < 1e-12:
            return ssec(a, b)
        slp = (w * stl - st * sl) / den
        ic = (sl - slp * st) / w
        return max(0.0, (SwL2[b] - SwL2[a]) - 2 * ic * sl - 2 * slp * stl +
                   w * ic * ic + 2 * ic * slp * st + slp * slp * st2)
    def slope(a, b):
        w = Sw[b] - Sw[a]
        st, st2 = SwT[b] - SwT[a], SwT2[b] - SwT2[a]
        sl, stl = SwL[b] - SwL[a], SwTL[b] - SwTL[a]
        den = w * st2 - st * st
        return (w * stl - st * sl) / den if abs(den) > 1e-12 else 0.0
    C = [0] + [bi[j + 1] for j in range(nb)]  # prefix raw counts per bin edge
    def cnt(a, b):
        return C[b] - C[a]
    def span(a, b):
        return ta[bi[b] - 1] - ta[bi[a]] if b > a else 0.0
    def okpre(a):
        return cnt(0, a) >= 6 and span(0, a) >= 10
    def okpost(a):
        return cnt(a, nb) >= 7 and span(a, nb) >= 14
    null = ssec(0, nb)
    bs = br = None
    for j in range(1, nb):
        if not (okpre(j) and okpost(j)):
            continue
        e = ssec(0, j) + ssec(j, nb)
        if bs is None or e < bs[0]:
            bs = (e, j)
        e2 = ssel(0, j) + ssel(j, nb)
        if br is None or e2 < br[0]:
            br = (e2, j)
    def se(n1, n2):
        return 1.25 * s * math.sqrt(1.0 / max(n1, 1) + 1.0 / max(n2, 1))
    # --- spike: peak bins well above baseline, then a stable recovery near baseline ---
    nb2 = nb
    p_early = med(L[:max(2, nb2 // 4)])
    mad_pre = 1.4826 * med([abs(x - p_early) for x in L[:max(2, nb2 // 4)]])
    lmax = max(L)
    m = L.index(lmax)
    thr_sp = max(0.10, 2.5 * mad_pre)
    if lmax - p_early > thr_sp and m >= 2:
        # peak segment: contiguous bins around m above half height
        hh = p_early + 0.5 * (lmax - p_early)
        a = m
        while a > 0 and L[a - 1] > hh:
            a -= 1
        b = m + 1
        while b < nb2 and L[b] > hh:
            b += 1
        # recovery: stable level in the last third of bins after the peak
        rb = b + max(1, (nb2 - b) // 2)
        if b < nb2 and cnt(a, b) >= 3 and span(a, b) >= 1.5 and cnt(b, nb2) >= 5 and span(b, nb2) >= 4:
            R = med(L[rb:])
            M = med([x for x in L[a:b] if x > hh]) if any(x > hh for x in L[a:b]) else lmax
            if M - p_early > thr_sp and M - R > max(0.08, 3 * se(cnt(a, b), cnt(rb, nb2))) and R - p_early < 0.6 * (M - p_early):
                k = bi[a]
                if k >= 6 and cnt(a, nb2) >= 7 and span(a, nb2) >= 14 and ta[k - 1] - ta[0] >= 10:
                    return "spike_recovery", half(ta, ya, k, (p_early + M) / 2, nc)
    # --- rise vs step ---
    rise_ok = step_ok = False
    if br is not None:
        _, j = br
        slp = slope(j, nb)
        slp0 = slope(0, j)
        third = max(1, (nb - j) // 3)
        f3 = med(L[j:j + third])
        l3 = med(L[nb - third:])
        n1 = max(1, cnt(j, j + third))
        n2 = max(1, cnt(nb - third, nb))
        P, Q = med(L[:j]), med(L[j:])
        rise_ok = slp > 0 and slp * span(j, nb) > 2 * max(0.0, slp0 * span(0, j)) and \
            l3 - f3 > max(0.08, 4 * se(n1, n2)) and \
            f3 - P > max(0.03, 3 * se(n1, cnt(0, j))) and \
            l3 - P > max(0.05, 4 * se(cnt(0, j), cnt(j, nb))) and br[0] < 0.85 * null and \
            (bs is None or br[0] < 0.90 * bs[0])
    if bs is not None:
        _, j = bs
        P, Q = med(L[:j]), med(L[j:])
        step_ok = Q - P > max(0.05, 4 * se(cnt(0, j), cnt(j, nb))) and bs[0] < 0.85 * null
    if rise_ok and (not step_ok or br[0] < 0.97 * bs[0]):
        _, j = br
        k = refine_rise(ta, ya, bi[j], s)
        if k >= 6 and ta[-1] - ta[k] >= 0 and nc - k >= 7 and ta[-1] - ta[k] >= 14 and ta[k - 1] - ta[0] >= 10:
            return "sustained_rise", 0.5 * (ta[k - 1] + ta[k])
    if step_ok:
        _, j = bs
        P, Q = med(L[:j]), med(L[j:])
        ne0 = max(6, bi[j] // 3)
        e0 = med(ya[:ne0])
        tp = max(1, j // 3)
        tp2 = max(1, (nb - j) // 3)
        pr = med(L[j - tp:j]) - med(L[:tp])
        if abs(Q - e0) < max(0.05, 4 * se(ne0, cnt(j, nb))):
            pass  # post level equals the early level: a return, not a new step
        elif pr > max(0.10, 4 * se(cnt(0, tp), cnt(j - tp, j))):
            k = refine_rise(ta, ya, bi[j], s)  # pre segment itself rises: two-stage / slow rise
            if k >= 6 and nc - k >= 7 and ta[-1] - ta[k] >= 14 and ta[k - 1] - ta[0] >= 10:
                return "sustained_rise", 0.5 * (ta[k - 1] + ta[k])
        elif med(L[nb - tp2:]) - med(L[j:j + tp2]) > max(0.08, 4 * se(cnt(j, j + tp2), cnt(nb - tp2, nb))):
            k = refine_rise(ta, ya, bi[j], s)  # post segment keeps rising: a rise, not a step
            if k >= 6 and nc - k >= 7 and ta[-1] - ta[k] >= 14 and ta[k - 1] - ta[0] >= 10:
                return "sustained_rise", 0.5 * (ta[k - 1] + ta[k])
        elif med(L[j:j + tp2]) - P < max(0.03, 3 * se(cnt(j, j + tp2), cnt(0, j))):
            pass  # post only rises at the very tail: unconfirmed, fall through to C
        else:
            k = refine_step(ta, ya, bi[j], s)
            if k >= 6 and nc - k >= 7 and ta[-1] - ta[k] >= 14 and ta[k - 1] - ta[0] >= 10:
                return "step_stable", half(ta, ya, k, (P + Q) / 2, nc)
    # --- rule C: clear departure only at the very end, 2-5 elevated readings ---
    r = rule_c(t, act, ta, ya, s)
    if r:
        return "insufficient_data", None
    return "no_change", None

def half(ta, ya, k, mid, nc):
    w = max(5, nc // 20)
    lo, hi = max(1, k - w), min(nc - 1, k + w)
    for i in range(lo, hi + 1):
        if ya[i] >= mid and med(ya[i:min(nc, i + 3)]) >= mid - 0.02:
            return 0.5 * (ta[i - 1] + ta[i])
    return 0.5 * (ta[k - 1] + ta[k])

def refine_step(ta, ya, k0, s):
    return _refine(ta, ya, k0, False)

def refine_rise(ta, ya, k0, s):
    # onset = first sustained local-slope jump (raw space), not the SSE kink:
    # the early rise is too weak for a changepoint fit to locate. Windows scale
    # with density so a 9-reading window never spans only a day on dense series.
    n = len(ta)
    vr = [10 ** x for x in ya]
    h = max(4, n // 200)
    q = max(6, n // 4)
    def wsl(a, b):
        a = max(0, a); b = min(n, b)
        if b - a < 6:
            return 0.0
        m = max(3, (b - a) // 4)
        f = med(vr[a:a + m]); l = med(vr[b - m:b])
        return (l - f) / max(ta[b - 1] - ta[a], 1e-9)
    samp = max(1, q // 60)
    s0 = med([wsl(i - h, i + h + 1) for i in range(6, q, samp)]) if q > 8 else 0.0
    samp2 = max(1, (n - k0) // 60)
    sp = med([wsl(i - h, i + h + 1) for i in range(max(6, k0), n - 5, samp2)]) if n - k0 > 8 else 0.0
    if sp <= s0:
        return k0
    thr = s0 + 0.2 * (sp - s0)
    p0 = med(vr[:q])
    st = max(1, n // 3000)
    for i in range(6, n - 10, st):
        if ta[i - 1] - ta[0] < 10 or ta[-1] - ta[i] < 14 or n - i < 7:
            continue
        if med(vr[i:i + max(3, h // 2)]) <= p0 * 1.03:
            continue
        if wsl(i - h, i + h + 1) > thr and wsl(i, i + 2 * h + 1) > thr and med(vr[i + h:i + 2 * h + 1]) > p0 * 1.15:
            return i
    return k0

def _refine(ta, ya, k0, rise):
    n = len(ta)
    w = max(10, n // 10)
    lo, hi = max(1, k0 - w), min(n - 1, k0 + w)
    st = [0.0]; st2 = [0.0]; sl = [0.0]; stl = [0.0]; sl2 = [0.0]
    for i in range(n):
        st.append(st[-1] + ta[i]); st2.append(st2[-1] + ta[i] ** 2)
        sl.append(sl[-1] + ya[i]); stl.append(stl[-1] + ta[i] * ya[i]); sl2.append(sl2[-1] + ya[i] ** 2)
    def c(a, b):
        m = b - a
        return max(0.0, (sl2[b] - sl2[a]) - (sl[b] - sl[a]) ** 2 / m) if m > 0 else 0.0
    def lin(a, b):
        m = b - a
        if m <= 0:
            return 0.0
        A, B = st[b] - st[a], st2[b] - st2[a]
        C, D = sl[b] - sl[a], stl[b] - stl[a]
        den = m * B - A * A
        if abs(den) < 1e-12:
            return c(a, b)
        sp = (m * D - A * C) / den
        ic = (C - sp * A) / m
        return max(0.0, (sl2[b] - sl2[a]) - 2 * ic * C - 2 * sp * D + m * ic * ic + 2 * ic * sp * A + sp * sp * B)
    best, bk = None, k0
    for k in range(lo, hi + 1):
        if k < 6 or n - k < 7 or ta[k - 1] - ta[0] < 10 or ta[-1] - ta[k] < 14:
            continue
        e = (lin(0, k) + lin(k, n)) if rise else (c(0, k) + c(k, n))
        if best is None or e < best:
            best, bk = e, k
    return bk

def rule_c(t, act, ta, ya, s):
    n = len(ta)
    if n < 15:
        return False
    b0 = med(ya[:max(6, n - 8)])
    te = max(0.10, 3.5 * s)
    # trailing elevated readings, tolerating one noise dip
    idx = []
    dips = 0
    for i in range(n - 1, -1, -1):
        if ya[i] > b0 + te:
            idx.append(i)
            dips = 0
        else:
            dips += 1
            if dips >= 2:
                break
            idx.append(i)
    idx = sorted(idx)
    if not idx:
        return False
    elev = [i for i in idx if ya[i] > b0 + te]
    if len(elev) < 2 or len(elev) > 5 or len(idx) > 7:
        return False
    if med([ya[i] for i in elev]) <= b0 + te:
        return False
    tf = ta[elev[0]]
    pre = [x for x in (t[i] for i in act) if x < tf]
    if not pre:
        return False
    tp = pre[-1]
    if tf - tp >= 5:
        return False
    tl = t[act[-1]]
    if tl - 0.5 * (tp + tf) >= 7:
        return False
    if len(elev) >= 2 and med([ya[i] for i in elev[-2:]]) < med([ya[i] for i in elev[:2]]) - 0.10:
        return False
    early = med(ya[:max(6, elev[0] - 9)]) if elev[0] > 6 else b0
    if abs(early - med([ya[i] for i in elev])) < te:
        return False
    return True

def main():
    ip = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    op = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(op, exist_ok=True)
    for fn in sorted(os.listdir(ip)):
        if not fn.endswith(".in"):
            continue
        try:
            with open(os.path.join(ip, fn), encoding="utf-8") as f:
                d = json.load(f)
            lab, on = classify(d["timestamps"], d["values"])
            if on is not None:
                on = round(min(max(on, d["timestamps"][0]), d["timestamps"][-1]), 4)
        except Exception:
            lab, on = "no_change", None
        with open(os.path.join(op, fn[:-3] + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": lab, "onset_time": on}) + "\n")

if __name__ == "__main__":
    main()

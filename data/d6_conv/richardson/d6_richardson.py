"""Richardson extrapolation of phi(t, r = 30 M0) in N = 6 from the finished runs.
    python3 -I d6_richardson.py CONV_DIR
Uses Float64 dr = 0.125, 0.0625, 0.03125 and Float128 dr = 0.25, 0.125, 0.0625 (CONV_DIR/float64, float128).
Writes CONV_DIR/richardson/: d6_richardson_phi_r30.csv, d6_richardson.json, d6_richardson_bw.pdf/png.

Order p = 4 (measured: Q = 16.0 / 17.3 on the fine Float64 triple, Q = 15.0 for f).
  phi_RE(h/2) = phi_{h/2} + (phi_{h/2} - phi_h) / (2^p - 1)
t < T_SWITCH: Float64 RE(0.0625, 0.03125); error = |RE(0.0625, 0.03125) - RE(0.125, 0.0625)|.
t >= T_SWITCH: Float128 RE(0.125, 0.0625); error = |phi_0.0625 - phi_0.125| / 7 (covers any order p >= 3;
the measured effective order of this pair on t = 150-200 is 3.6).
"""
import sys, os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
                     "legend.fontsize": 7, "legend.frameon": False, "xtick.direction": "in",
                     "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                     "savefig.bbox": "tight", "savefig.dpi": 200, "mathtext.fontset": "cm"})


def lagr(t, y, tq, n=10):
    out = np.empty_like(tq)
    idx = np.searchsorted(t, tq)
    for k, (q, i) in enumerate(zip(tq, idx)):
        i0 = min(max(i - n // 2, 0), len(t) - n)
        x, f = t[i0:i0 + n], y[i0:i0 + n]
        s = 0.0
        for j in range(n):
            w = 1.0
            for m in range(n):
                if m != j:
                    w *= (q - x[m]) / (x[j] - x[m])
            s += w * f[j]
        out[k] = s
    return out


T_SWITCH = 150.0   # Float64 extrapolation (more accurate) before; Float128 extrapolation from here on


def main():
    c = sys.argv[1]
    out = os.path.join(c, "richardson")
    os.makedirs(out, exist_ok=True)
    tg = np.arange(10.0, 1000.0001, 0.5)

    def L(name, col=2):
        d = np.loadtxt(os.path.join(c, name), delimiter=",", skiprows=1)
        return lagr(d[:, 0], d[:, col], tg)

    p64 = {k: L(f"float64/D6_T1000_obs30_f64_dr{k}.csv") for k in ("0p125", "0p0625", "0p03125")}
    f64 = {k: L(f"float64/D6_T1000_obs30_f64_dr{k}.csv", 1) for k in ("0p125", "0p0625", "0p03125")}
    q = {k: L(f"float128/D6_T1000_obs30_f128_dr{k}.csv") for k in ("0p25", "0p125", "0p0625")}
    re_fine = p64["0p03125"] + (p64["0p03125"] - p64["0p0625"]) / 15
    re_coarse = p64["0p0625"] + (p64["0p0625"] - p64["0p125"]) / 15
    err64 = np.abs(re_fine - re_coarse)
    re_q = q["0p0625"] + (q["0p0625"] - q["0p125"]) / 15
    err_q = np.abs(q["0p0625"] - q["0p125"]) / 7

    early = tg < T_SWITCH
    best = np.where(early, re_fine, re_q)
    err = np.where(early, err64, err_q)
    src = np.where(early, "RE_f64(0.0625,0.03125)", "RE_f128(0.125,0.0625)")
    m = (tg >= 150) & (tg < 200)
    e1 = np.sqrt(np.mean((q["0p125"] - re_fine)[m] ** 2)); e2 = np.sqrt(np.mean((q["0p0625"] - re_fine)[m] ** 2))
    p_eff = float(np.log2(e1 / e2))

    with open(os.path.join(out, "d6_richardson_phi_r30.csv"), "w") as fh:
        fh.write("t,phi_best,err_estimate,source,phi_f128_dr0p0625,phi_f128_dr0p125,phi_RE_f128,phi_RE_f64_fine\n")
        for i in range(len(tg)):
            fh.write(f"{tg[i]!r},{best[i]!r},{err[i]!r},{src[i]},{q['0p0625'][i]!r},{q['0p125'][i]!r},{re_q[i]!r},{re_fine[i]!r}\n")

    def rms(x, mm):
        return float(np.sqrt(np.mean(x[mm] ** 2)))

    wins = [(10, 30), (30, 60), (60, 100), (100, 150), (150, 200), (200, 250), (250, 300), (300, 400),
            (400, 600), (600, 800), (800, 1000)]
    table = {}
    for a, b in wins:
        mm = (tg >= a) & (tg < b)
        row = dict(phi=rms(best, mm), rel_err=rms(err, mm) / rms(best, mm),
                   rel_correction_f64=rms(re_fine - p64["0p03125"], mm) / rms(re_fine, mm),
                   rel_diff_f128_0p125_vs_RE64=rms(q["0p125"] - re_fine, mm) / rms(re_fine, mm),
                   rel_diff_RE128_vs_RE64=rms(re_q - re_fine, mm) / rms(re_fine, mm),
                   Q_f128=rms(q["0p25"] - q["0p125"], mm) / rms(q["0p125"] - q["0p0625"], mm),
                   rel_correction_f128=rms(re_q - q["0p0625"], mm) / rms(re_q, mm))
        if a < 150:
            row["effective_order_f128_pair"] = None
        else:
            tr = rms(q["0p125"] - re_fine, mm)
            row["effective_order_f128_pair"] = float(np.log2(rms(q["0p25"] - re_fine, mm) / tr))
        table[f"{a}-{b}"] = row
    # f(t)
    fre = f64["0p03125"] + (f64["0p03125"] - f64["0p0625"]) / 15
    fre2 = f64["0p0625"] + (f64["0p0625"] - f64["0p125"]) / 15
    summary = dict(order=4, t_switch=T_SWITCH, effective_order_f128_fine_pair_150_200=p_eff, windows=table,
                   f_RE_t1000=float(fre[-1]), f_RE_err_t1000=float(abs(fre[-1] - fre2[-1])))
    with open(os.path.join(out, "d6_richardson.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    def sm(y, n=21):
        return np.sqrt(np.convolve(y ** 2, np.ones(n) / n, mode="same"))

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.4, 4.2), sharex=True)
    a1.semilogy(tg, np.abs(best), color="k", label=r"$|\varphi_{\rm best}|$")
    a1.semilogy(tg, err, color="0.5", ls="--", label="error estimate")
    a1.axvline(T_SWITCH, color="0.7", lw=0.5)
    a1.set_ylabel(r"at $r=30M_0$")
    a1.set_ylim(1e-27, 1e-5)
    a1.legend(loc="upper right")
    a2.semilogy(tg[5:-10], (sm(err) / sm(best))[5:-10], color="k", label="relative error estimate")
    k4 = (tg <= T_SWITCH) & (tg >= 12)
    a2.semilogy(tg[k4], (sm(re_fine - p64["0p03125"]) / sm(re_fine))[k4],
                color="0.5", ls=":", label=r"correction to Float64 $\Delta r=0.03125$")
    mm = tg >= 100
    a2.semilogy(tg[mm][5:-10], (sm(re_q - q["0p0625"]) / sm(re_q))[mm][5:-10], color="0.4", ls="--",
                label=r"correction to Float128 $\Delta r=0.0625$")
    a2.axvline(T_SWITCH, color="0.7", lw=0.5)
    a2.set_ylim(1e-9, 1e-1)
    a2.set_xlim(0, 1000)
    a2.set_xlabel(r"$t/M_0$")
    a2.set_ylabel("relative")
    a2.legend(loc="lower right", fontsize=6)
    fig.savefig(os.path.join(out, "d6_richardson_bw.pdf"))
    fig.savefig(os.path.join(out, "d6_richardson_bw.png"))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()

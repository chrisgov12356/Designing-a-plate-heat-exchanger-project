"""
sensitivity.py
Sensitivity of the candidate designs to uncertain inputs: local (one at a
time), Morris screening and Sobol indices (SALib, Herman & Usher 2017).

Outputs studied: miscella outlet temperature T_c_out (thermal constraint,
>= 70 C) and cold-side pressure drop dP_c (hydraulic constraint, <= 100 kPa,
the binding side). Hot-side dP is computed and reported in the tables.

Only UNCERTAIN inputs are varied. Design choices (plate count, passes, plate
gap) are fixed for each design studied and explored with the design search
(design_search.py) and the design map (diagrams.py) instead. Varying the
plate gap here would make it "explain" the pressure drop almost by
construction.

Each range has its basis in PARAMS (column "basis", also saved to
results/sensitivity_ranges.csv). Most are ASSUMED exploration ranges, not
measured confidence intervals. Samples are uniform over each range, so the
"feasible fraction" is the share of this box that meets both limits, not a
probability. The study uses the constant-property model, which is several
times faster; temperature-dependent properties shift the outlet by about
1 C (see phe_variable.py) but do not change which inputs matter.

Run:  python sensitivity.py              full run (Sobol N=1024, ~3 min on 8 cores)
      python sensitivity.py --quick      smoke test (Sobol N=64)
"""
import argparse
import csv
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path

import numpy as np
import matplotlib
import matplotlib.ticker
import matplotlib.pyplot as plt
from SALib.sample import morris as morris_sample, sobol as sobol_sample
from SALib.analyze import morris as morris_analyze, sobol as sobol_analyze

from inputs import Design, HOT, COLD, T_C_TARGET, DP_LIMIT
from phe import rate_distributed

BASE = Design()


@dataclass(frozen=True)
class Param:
    name: str
    label: str
    lo: float
    hi: float
    nominal: float
    basis: str


PARAMS = [
    Param("T_h_in", "hot-water inlet T (C)", 85.0, 95.0, HOT.T_in,
          "ASSUMED plant operating swing of +/-5 C (proposal, section 5)"),
    Param("m_h", "hot-water flow (kg/s)", 0.85 * HOT.m, 1.15 * HOT.m, HOT.m,
          "ASSUMED plant operating swing of +/-15 % (proposal, section 5)"),
    Param("nu_mult", "Nu multiplier (-)", 0.8, 1.2, 1.0,
          "ASSUMED +/-20 % correlation error: the capstone correlation "
          "ignores the chevron angle"),
    Param("re_exp", "Re exponent (-)", 0.60, 0.70, 0.65,
          "ASSUMED +/-0.05 about the capstone's 0.65, anchored at Re = 4000"),
    Param("R_f_h", "fouling, hot side", 0.0, 2 * BASE.R_f_h, BASE.R_f_h,
          "clean (0) to twice the Sinnott (2005) value used in the capstone"),
    Param("R_f_c", "fouling, cold side", 0.0, 2 * BASE.R_f_c, BASE.R_f_c,
          "clean (0) to twice the Sinnott (2005) value used in the capstone"),
    Param("jf_mult", "friction multiplier (-)", 0.8, 1.2, 1.0,
          "ASSUMED +/-20 % error in the capstone friction correlation "
          "j_f = 0.6 Re^-0.3 (ignores the chevron angle)"),
    Param("mu_c", "miscella viscosity", 0.7 * COLD.mu, 1.3 * COLD.mu, COLD.mu,
          "ASSUMED +/-30 %: no measured miscella viscosity; the 7 wt% "
          "mixing-rule value (0.37 mPa s at 40 C) is 28 % below nominal"),
]
NAMES = [p.name for p in PARAMS]
LABELS = [p.label for p in PARAMS]
PROBLEM = dict(num_vars=len(PARAMS), names=NAMES,
               bounds=[[p.lo, p.hi] for p in PARAMS])
NOMINAL = np.array([p.nominal for p in PARAMS])

# (passes, plates): smallest feasible 3-pass and 2-pass designs (constant
# properties) and the recommended 3-pass design with margin
DESIGNS = [(3, 49), (2, 59), (3, 85)]
OUTPUTS = [("T_c_out", "miscella outlet T (C)", T_C_TARGET),
           ("dP_c", "cold-side dP (kPa)", DP_LIMIT / 1e3)]

# reference palette: categorical slots 1-2, text inks, recessive axes
BLUE, ORANGE = "#257de0", "#f47230"
INK, INK2, GRID = "#191919", "#666666", "#e0e0e0"


def evaluate(x, passes, plates, M=20):
    """Rate one design for one input vector x (ordered as PARAMS)."""
    v = dict(zip(NAMES, x))
    d = replace(BASE, n_plates=plates, passes_h=passes, passes_c=passes,
                nu_mult=v["nu_mult"], re_exp=v["re_exp"], jf_mult=v["jf_mult"],
                R_f_h=v["R_f_h"], R_f_c=v["R_f_c"])
    hot = replace(HOT, T_in=v["T_h_in"], m=v["m_h"])
    cold = replace(COLD, mu=v["mu_c"])
    r = rate_distributed(d, hot=hot, cold=cold, M=M)
    return r["T_c_out"], r["dP_c"] / 1e3, r["dP_h"] / 1e3, r["Q"] / 1e3


def run_many(X, passes, plates, M, workers):
    """Evaluate rows of X in parallel; returns array (n, 4)."""
    f = partial(evaluate, passes=passes, plates=plates, M=M)
    if workers <= 1:
        return np.array([f(x) for x in X])
    with ProcessPoolExecutor(workers) as ex:
        return np.array(list(ex.map(f, X, chunksize=max(1, len(X) // (8 * workers)))))


# ---------------------------------------------------------------- analyses

def local_sensitivity(passes, plates, M, workers):
    """One-at-a-time: output at each range end, plus normalized elasticities
    (dy/dx)(x/y) at nominal from a +/-1 % central difference. Elasticity of
    duty Q is used for the thermal side (a Celsius outlet T has no natural
    zero); parameters with zero nominal value get no elasticity."""
    rows, X = [], [NOMINAL]
    for i, p in enumerate(PARAMS):
        for val in (p.lo, p.hi, p.nominal * 0.99, p.nominal * 1.01):
            x = NOMINAL.copy(); x[i] = val; X.append(x)
    Y = run_many(np.array(X), passes, plates, M, workers)
    y0, Y = Y[0], Y[1:].reshape(len(PARAMS), 4, 4)
    for i, p in enumerate(PARAMS):
        lo, hi, dn, up = Y[i]
        el = lambda k: (up[k] - dn[k]) / (0.02 * y0[k]) if p.nominal else np.nan
        rows.append(dict(param=p.name, T_lo=lo[0], T_hi=hi[0],
                         dPc_lo=lo[1], dPc_hi=hi[1], dPh_lo=lo[2], dPh_hi=hi[2],
                         elast_Q=el(3), elast_dPc=el(1)))
    return y0, rows


def morris(passes, plates, M, workers, r, seed):
    X = morris_sample.sample(PROBLEM, N=r, num_levels=4, seed=seed)
    Y = run_many(X, passes, plates, M, workers)
    return {key: morris_analyze.analyze(PROBLEM, X, Y[:, k], num_levels=4, seed=seed)
            for k, (key, _, _) in enumerate(OUTPUTS)}


def sobol(passes, plates, M, workers, N, seed):
    X = sobol_sample.sample(PROBLEM, N, calc_second_order=False, seed=seed)
    Y = run_many(X, passes, plates, M, workers)
    S = {key: sobol_analyze.analyze(PROBLEM, Y[:, k], calc_second_order=False, seed=seed)
         for k, (key, _, _) in enumerate(OUTPUTS)}
    ok = (Y[:, 0] >= T_C_TARGET) & (Y[:, 1] <= DP_LIMIT / 1e3) & (Y[:, 2] <= DP_LIMIT / 1e3)
    stats = dict(n=len(Y), feasible=ok.mean(),
                 thermal_fail=(Y[:, 0] < T_C_TARGET).mean(),
                 hydraulic_fail=((Y[:, 1] > DP_LIMIT / 1e3) | (Y[:, 2] > DP_LIMIT / 1e3)).mean())
    return S, stats


# ---------------------------------------------------------------- figures

def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=8)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def design_title(passes, plates):
    return f"{passes} pass, {plates} plates"


def plot_tornado(local, path):
    fig, axes = plt.subplots(len(DESIGNS), 2, figsize=(10, 3.2 * len(DESIGNS)), squeeze=False)
    for row, (des, (y0, rows)) in enumerate(local.items()):
        for col, (key, label, limit) in enumerate(OUTPUTS):
            ax = axes[row, col]
            lo_k, hi_k = ("T_lo", "T_hi") if key == "T_c_out" else ("dPc_lo", "dPc_hi")
            base = y0[0] if key == "T_c_out" else y0[1]
            order = sorted(range(len(rows)),
                           key=lambda i: abs(rows[i][hi_k] - rows[i][lo_k]))
            y = np.arange(len(order))
            lo = np.array([rows[i][lo_k] for i in order]) - base
            hi = np.array([rows[i][hi_k] for i in order]) - base
            ax.barh(y + 0.19, lo, 0.36, left=base, color=BLUE, edgecolor="white",
                    lw=0.8, label="input at low end")
            ax.barh(y - 0.19, hi, 0.36, left=base, color=ORANGE, edgecolor="white",
                    lw=0.8, label="input at high end")
            ax.axvline(base, color=INK2, lw=0.8)
            ax.axvline(limit, color=INK, lw=0.9, ls="--")
            ax.text(limit, len(order) - 0.4, " limit", color=INK, fontsize=8, va="bottom")
            ax.set_yticks(y, [LABELS[i] for i in order])
            ax.set_xlabel(label, color=INK, fontsize=9)
            ax.set_title(f"{design_title(*des)}  (nominal {base:.1f}, solid line)",
                         color=INK, fontsize=10, loc="left")
            if key == "dP_c":
                ax.set_xscale("log")
                ticks = [5, 10, 20, 50, 100, 200, 500]
                ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
                ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
                ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
            style(ax)
    axes[0, 0].legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle("One-at-a-time swings across each input's range (others at nominal)",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_morris(morris_res, path):
    fig, axes = plt.subplots(len(DESIGNS), 2, figsize=(10, 3.4 * len(DESIGNS)), squeeze=False)
    for row, (des, res) in enumerate(morris_res.items()):
        for col, (key, label, _) in enumerate(OUTPUTS):
            ax, m = axes[row, col], res[key]
            ax.scatter(m["mu_star"], m["sigma"], s=36, color=BLUE,
                       edgecolor="white", lw=1.2, zorder=3)
            # label up to five most influential inputs, skipping negligible ones
            top = [i for i in np.argsort(m["mu_star"])[::-1][:5]
                   if m["mu_star"][i] > 0.03 * np.max(m["mu_star"])]
            for i in top:
                ax.annotate(LABELS[i], (m["mu_star"][i], m["sigma"][i]),
                            xytext=(5, 3), textcoords="offset points",
                            fontsize=7.5, color=INK)
            lim = max(np.max(m["mu_star"]), np.max(m["sigma"])) * 1.15
            ax.plot([0, lim], [0, lim], color=INK2, lw=0.7, ls=":")  # sigma = mu*
            ax.set(xlim=(0, lim), ylim=(0, lim))
            ax.set_xlabel(f"mu*  (mean |elementary effect|, {label})", color=INK, fontsize=9)
            ax.set_ylabel("sigma (spread)", color=INK, fontsize=9)
            ax.set_title(design_title(*des), color=INK, fontsize=10, loc="left")
            ax.grid(axis="y", color=GRID, lw=0.6)
            style(ax)
    fig.suptitle("Morris screening: far right = influential; above dotted line = "
                 "nonlinear or interacting", color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_sobol(sobol_res, path):
    fig, axes = plt.subplots(len(DESIGNS), 2, figsize=(10, 3.2 * len(DESIGNS)),
                             squeeze=False, sharey=True)
    for row, (des, (S, _)) in enumerate(sobol_res.items()):
        for col, (key, label, _) in enumerate(OUTPUTS):
            ax, s = axes[row, col], S[key]
            y = np.arange(len(PARAMS))[::-1]
            ax.barh(y + 0.19, s["S1"], 0.36, xerr=s["S1_conf"], color=BLUE,
                    edgecolor="white", lw=0.8, error_kw=dict(lw=0.8, ecolor=INK2),
                    label="first order S1")
            ax.barh(y - 0.19, s["ST"], 0.36, xerr=s["ST_conf"], color=ORANGE,
                    edgecolor="white", lw=0.8, error_kw=dict(lw=0.8, ecolor=INK2),
                    label="total order ST")
            ax.set_yticks(y, LABELS)
            ax.set_xlim(-0.05, 1.05)
            ax.axvline(0, color=INK2, lw=0.8)
            ax.set_xlabel(f"share of variance in {label}", color=INK, fontsize=9)
            ax.set_title(design_title(*des), color=INK, fontsize=10, loc="left")
            style(ax)
    axes[0, 1].legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("Sobol indices (whiskers: 95 % bootstrap interval)",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- output

def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--quick", action="store_true", help="small samples for a smoke test")
    ap.add_argument("--sobol-n", type=int, default=1024, help="Sobol base sample (power of 2)")
    ap.add_argument("--morris-r", type=int, default=50, help="Morris trajectories")
    ap.add_argument("--cells", type=int, default=20, help="cells per channel (M)")
    ap.add_argument("--workers", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="results", help="folder for CSV tables")
    a = ap.parse_args()
    if a.quick:
        a.sobol_n, a.morris_r, a.cells = 64, 8, 10
    matplotlib.use("Agg")
    out, figs = Path(a.out), Path("figures")
    out.mkdir(exist_ok=True); figs.mkdir(exist_ok=True)

    local, morris_res, sobol_res = {}, {}, {}
    loc_rows, mor_rows, sob_rows = [], [], []
    for passes, plates in DESIGNS:
        des, t0 = (passes, plates), time.perf_counter()
        tag = design_title(passes, plates)
        local[des] = local_sensitivity(passes, plates, a.cells, a.workers)
        morris_res[des] = morris(passes, plates, a.cells, a.workers, a.morris_r, a.seed)
        sobol_res[des] = sobol(passes, plates, a.cells, a.workers, a.sobol_n, a.seed)
        y0, rows = local[des]
        S, st = sobol_res[des]

        print(f"\n=== {tag}  ({time.perf_counter() - t0:.0f} s) ===")
        print(f"nominal: T_c_out {y0[0]:.2f} C, dP cold {y0[1]:.1f} kPa, "
              f"dP hot {y0[2]:.1f} kPa, duty {y0[3]:.0f} kW")
        print(f"Sobol sample ({st['n']} runs): meets both limits {st['feasible']:.0%}, "
              f"T < {T_C_TARGET:.0f} C {st['thermal_fail']:.0%}, "
              f"dP > {DP_LIMIT/1e3:.0f} kPa {st['hydraulic_fail']:.0%}")
        print(f"{'input':<24}{'T lo..hi (C)':>16}{'dPc lo..hi (kPa)':>20}"
              f"{'e_Q':>7}{'e_dPc':>7}{'ST(T)':>7}{'ST(dP)':>7}")
        for i, r in enumerate(rows):
            print(f"{LABELS[i]:<24}{r['T_lo']:7.2f}..{r['T_hi']:<7.2f}"
                  f"{r['dPc_lo']:10.1f}..{r['dPc_hi']:<8.1f}"
                  f"{r['elast_Q']:7.2f}{r['elast_dPc']:7.2f}"
                  f"{S['T_c_out']['ST'][i]:7.2f}{S['dP_c']['ST'][i]:7.2f}")

        for r in rows:
            loc_rows.append(dict(design=tag, **r))
        for key, _, _ in OUTPUTS:
            m, s = morris_res[des][key], S[key]
            for i, n in enumerate(NAMES):
                mor_rows.append(dict(design=tag, output=key, param=n,
                                     mu_star=m["mu_star"][i], mu_star_conf=m["mu_star_conf"][i],
                                     sigma=m["sigma"][i]))
                sob_rows.append(dict(design=tag, output=key, param=n,
                                     S1=s["S1"][i], S1_conf=s["S1_conf"][i],
                                     ST=s["ST"][i], ST_conf=s["ST_conf"][i],
                                     feasible_fraction=st["feasible"]))

    write_csv(out / "sensitivity_ranges.csv",
              [dict(param=p.name, label=p.label, low=p.lo, high=p.hi,
                    nominal=p.nominal, basis=p.basis) for p in PARAMS])
    write_csv(out / "sensitivity_local.csv", loc_rows)
    write_csv(out / "sensitivity_morris.csv", mor_rows)
    write_csv(out / "sensitivity_sobol.csv", sob_rows)
    plot_tornado(local, figs / "sensitivity_tornado.png")
    plot_morris(morris_res, figs / "sensitivity_morris.png")
    plot_sobol(sobol_res, figs / "sensitivity_sobol.png")
    print(f"\nSaved {out}/sensitivity_*.csv and figures/sensitivity_*.png")


if __name__ == "__main__":
    main()

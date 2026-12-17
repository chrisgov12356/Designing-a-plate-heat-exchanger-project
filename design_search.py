"""
design_search.py
Find the fewest plates, for each pass arrangement, that reach the miscella
target outlet temperature and keep both pressure drops within the limit;
repeat for operating scenarios (nominal and worst case) with either the
constant- or variable-property model; plot duty and pressure drop against
plate count.

Run:  python design_search.py               constant-property search + sweep plot
      python design_search.py --scenarios   also the scenario table (about 1 min)
"""
from dataclasses import replace
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from inputs import Design, HOT, COLD, T_C_TARGET, DP_LIMIT
from phe import rate_distributed


def meets_constraints(r):
    """(thermal_ok, hydraulic_ok) for a rating result."""
    thermal = r["T_c_out"] >= T_C_TARGET
    hydraulic = r["dP_c"] <= DP_LIMIT and r["dP_h"] <= DP_LIMIT
    return thermal, hydraulic


def first_true(pred, lo, hi, coarse=8):
    """Smallest odd n in [lo, hi] (step 2) with pred(n) true, for pred monotone
    in n (false ... false true ... true). Scans in steps of `coarse`, then steps
    back by 2. Returns (n, cache) or (None, cache); cache maps n -> pred result."""
    cache = {}
    def ev(n):
        if n not in cache:
            cache[n] = pred(n)
        return cache[n][0]
    n = lo
    while n <= hi and not ev(n):
        n += coarse
    if n > hi:
        n = hi if (hi - lo) % 2 == 0 else hi - 1
        if not ev(n):
            return None, cache
    while n - 2 >= lo and ev(n - 2):
        n -= 2
    return n, cache


def smallest_design(max_plates=151, max_passes=3, base=Design(), rate=None):
    """Fewest plates per pass arrangement meeting BOTH outlet T and dP limits.

    The search does not stop at the first thermally sufficient design: if
    that one fails the pressure-drop limit it keeps adding plates, because
    more channels per pass lower the velocity and the pressure drop.
    Both conditions are monotone in plate count (duty rises, dP falls), so
    a coarse-then-fine scan finds the same answer as checking every count.

    rate: function Design -> rating result (default: constant-property
    rate_distributed). Returns one dict per pass arrangement with keys
      passes, n_thermal, r_thermal   fewest plates reaching 70 C (or None)
      n, r                           fewest plates passing both (or None)
    """
    rate = rate or rate_distributed
    results = []
    for P in range(1, max_passes + 1):
        entry = dict(passes=P, n_thermal=None, r_thermal=None, n=None, r=None)
        lo = 2 * P + 1  # N-1 channels: P hot and P cold, one per pass
        def rated(n):
            r = rate(replace(base, n_plates=n, passes_h=P, passes_c=P))
            return meets_constraints(r), r
        memo = {}
        def cached_rating(n):
            # setdefault(n, rated(n)) would evaluate rated(n) on cache hits too.
            if n not in memo:
                memo[n] = rated(n)
            return memo[n]
        def thermal(n):
            constraints, r = cached_rating(n)
            return constraints[0], r
        def both(n):
            constraints, r = cached_rating(n)
            return all(constraints), r
        n_t, _ = first_true(thermal, lo, max_plates)
        if n_t is not None:
            entry.update(n_thermal=n_t, r_thermal=memo[n_t][1])
            n_b, _ = first_true(both, n_t, max_plates, coarse=2)
            if n_b is not None:
                entry.update(n=n_b, r=memo[n_b][1])
        results.append(entry)
    return results


def energy_limit(hot, hot_props=None, cold=COLD, cold_props=None):
    """(heat the hot water can give, heat the miscella needs), both in W.

    The most the hot water can give is cooling all the way to the miscella inlet
    temperature (an infinitely large exchanger). If that is less than the heat
    needed to bring the miscella to the target, no design can work."""
    import properties
    from phe_variable import enthalpy
    hp = hot_props or properties.water
    cp_ = cold_props or properties.miscella
    available = hot.m * enthalpy(hp, cold.T_in, hot.T_in)
    needed = cold.m * enthalpy(cp_, cold.T_in, T_C_TARGET)
    return available, needed


def scenarios():
    """Scenarios for the margin study: (name, base Design, hot stream, rate).
    Each worst-case factor is applied on its own (ranges from the sensitivity
    study), then the exchanger-side factors together, then everything."""
    from phe_variable import rate_variable
    d0 = Design()
    foul = dict(R_f_h=2 * d0.R_f_h, R_f_c=2 * d0.R_f_c)
    hot85, hot_low = replace(HOT, T_in=85.0), replace(HOT, m=0.85 * HOT.m)
    hot_worst = replace(HOT, T_in=85.0, m=0.85 * HOT.m)
    var = lambda hot: (lambda d: rate_variable(d, hot=hot, M=20))
    return [
        ("nominal, constant properties", d0, HOT, lambda d: rate_distributed(d, M=20)),
        ("nominal", d0, HOT, var(HOT)),
        ("hot water at 85 C", d0, hot85, var(hot85)),
        ("hot-water flow -15 %", d0, hot_low, var(hot_low)),
        ("fouling 2x", replace(d0, **foul), HOT, var(HOT)),
        ("Nu correlation -20 %", replace(d0, nu_mult=0.8), HOT, var(HOT)),
        ("fouling 2x and Nu -20 %", replace(d0, nu_mult=0.8, **foul), HOT, var(HOT)),
        ("85 C, -15 % flow, fouling 2x, Nu -20 %", replace(d0, nu_mult=0.8, **foul),
         hot_worst, var(hot_worst)),
    ]


def scenario_table(max_plates=241):
    """Smallest feasible design per pass arrangement for every scenario.
    Scenarios that fail the energy limit are reported without searching."""
    rows = []
    for name, base, hot, rate in scenarios():
        available, needed = energy_limit(hot)
        common = dict(scenario=name, available_kW=available / 1e3, needed_kW=needed / 1e3)
        if available < needed:
            rows += [dict(common, passes=P, plates=None, T_c_out=None, dP_cold_kPa=None,
                          note="impossible: hot water cannot supply the heat")
                     for P in (1, 2, 3)]
            continue
        for e in smallest_design(max_plates=max_plates, base=base, rate=rate):
            r = e["r"]
            rows.append(dict(common, passes=e["passes"], plates=e["n"],
                             T_c_out=r["T_c_out"] if r else None,
                             dP_cold_kPa=r["dP_c"] / 1e3 if r else None,
                             note="" if r else f"none up to {max_plates} plates"))
    return rows


def best_design(results):
    """Feasible design with the fewest plates (ties: fewer passes)."""
    feasible = [e for e in results if e["n"] is not None]
    return min(feasible, key=lambda e: (e["n"], e["passes"])) if feasible else None


def sweep_plot(base=Design(), max_plates=121, path="figures/duty_vs_plates.png"):
    """Duty and cold-side pressure drop against plate count for 1-3 passes."""
    Q_req = COLD.C * (T_C_TARGET - COLD.T_in)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for P, c in [(1, "C0"), (2, "C1"), (3, "C2")]:
        N = np.arange(4 * P + 1, max_plates, 2)
        R = [rate_distributed(replace(base, n_plates=n, passes_h=P, passes_c=P), M=20)
             for n in N]
        ax[0].plot(N, [r["Q"] / 1e3 for r in R], c, label=f"{P} pass")
        ax[1].plot(N, [r["dP_c"] / 1e3 for r in R], c)
    ax[0].axhline(Q_req / 1e3, color="k", ls="--", lw=0.8, label="required duty")
    ax[0].set(xlabel="number of plates (-)", ylabel="duty (kW)")
    ax[0].legend(frameon=False)
    ax[1].axhline(DP_LIMIT / 1e3, color="k", ls="--", lw=0.8)
    ax[1].set(xlabel="number of plates (-)", ylabel="cold-side pressure drop (kPa)",
              yscale="log")
    fig.tight_layout()
    Path(path).parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=150)
    return fig


if __name__ == "__main__":
    def line(n, r):
        return (f"{n:3d} plates, duty {r['Q']/1e3:7.1f} kW, out {r['T_c_out']:5.1f} C, "
                f"dP hot {r['dP_h']/1e3:6.1f} kPa, cold {r['dP_c']/1e3:6.1f} kPa")

    results = smallest_design()
    print(f"Smallest designs: miscella out >= {T_C_TARGET:.0f} C and "
          f"dP <= {DP_LIMIT/1e3:.0f} kPa on each side")
    for e in results:
        P = e["passes"]
        if e["n"] is None:
            print(f"  {P} pass: no feasible design up to the plate limit")
            continue
        if e["n_thermal"] != e["n"]:
            print(f"  {P} pass: {line(e['n_thermal'], e['r_thermal'])}  "
                  f"(70 C reached, exceeds dP limit)")
        print(f"  {P} pass: {line(e['n'], e['r'])}  OK")
    best = best_design(results)
    if best:
        print(f"Best: {best['passes']} pass, {best['n']} plates")
    sweep_plot()
    print("Saved figures/duty_vs_plates.png")
    import sys
    if "--scenarios" in sys.argv:
        print("\nSmallest feasible design per scenario (variable properties unless stated):")
        rows = scenario_table()
        import csv
        Path("results").mkdir(exist_ok=True)
        with open("results/scenarios.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("  (saved results/scenarios.csv)")
        for row in rows:
            print(f"  {row['scenario']:<40} {row['passes']} pass: "
                  + (f"{row['plates']:>4} plates, out {row['T_c_out']:.1f} C, "
                     f"dP cold {row['dP_cold_kPa']:5.1f} kPa" if row['plates'] else
                     f"  -- {row['note']} (available {row['available_kW']:.0f} kW, "
                     f"needed {row['needed_kW']:.0f} kW)"))

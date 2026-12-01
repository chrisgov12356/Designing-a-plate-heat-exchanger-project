"""
design_search.py
Find the fewest plates, for each pass arrangement, that reach the miscella
target outlet temperature, and plot duty and pressure drop against plate count.

Run:  python design_search.py
"""
from dataclasses import replace
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from inputs import Design, COLD, T_C_TARGET, DP_LIMIT
from phe import rate_distributed


def smallest_design(max_plates=151, max_passes=3, base=None):
    """Fewest feasible odd-plate designs for equal passes 1..max_passes.

    Search continues after a thermal-only solution. None is returned for an
    arrangement with no feasible design within the stated search bounds.
    """
    base = Design() if base is None else base
    results = []
    for P in range(1, max_passes + 1):
        for n in range(2 * P + 1, max_plates + 1, 2):
            d = replace(base, n_plates=n, passes_h=P, passes_c=P)
            r = rate_distributed(d)
            if (r["T_c_out"] >= T_C_TARGET and
                    max(r["dP_h"], r["dP_c"]) <= DP_LIMIT):
                results.append((P, n, r, True))
                break
    return results


def sweep_plot(base=Design(), max_plates=121, path="figures/duty_vs_plates.png"):
    """Duty and cold-side pressure drop against plate count for 1-3 passes."""
    Q_req = COLD.C * (T_C_TARGET - COLD.T_in)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for P, c in [(1, "C0"), (2, "C1"), (3, "C2")]:
        N = np.arange(2 * P + 1, max_plates, 2)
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
    print("Smallest designs meeting the 70 C outlet target:")
    for P, n, r, ok in smallest_design():
        print(f"  {P} pass: {n:3d} plates, duty {r['Q']/1e3:7.1f} kW, "
              f"dP hot {r['dP_h']/1e3:6.1f} kPa, cold {r['dP_c']/1e3:6.1f} kPa  "
              f"{'OK' if ok else 'exceeds dP limit'}")
    sweep_plot()
    print("Saved figures/duty_vs_plates.png")
    plt.show()

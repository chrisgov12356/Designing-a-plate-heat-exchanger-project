"""
boiling_check.py
Does the miscella stay liquid? Hexane boils at 68.7 C at 1 atm, below the
70 C target, so the exchanger only works if the miscella is kept under
pressure. This script finds the pressure needed.

For each design, the variable-property model gives the temperature field.
The hottest point the miscella touches is the surface on its side of a plate
(the fouling layer, if any), at T_s = T_bulk + q / h_cold, where
q = U (T_hot - T_cold) is the local heat flux. A clean exchanger has a higher
U and so a hotter surface, so both clean and fouled cases are checked.

Boiling starts where the local pressure falls below the miscella bubble
pressure at T_s (Raoult's law, oil non-volatile; properties.py). The pressure
is lowest at the miscella outlet, so we require

    outlet pressure  >= bubble pressure at the hottest surface temperature
    inlet pressure   =  outlet pressure + cold-side pressure drop

which is conservative: the hottest surface is not at the outlet.

Run:  python boiling_check.py      saves results/boiling.csv
"""
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from inputs import Design, T_C_TARGET
from phe import channel_layout, overall_U
from phe_variable import rate_variable
import properties

DESIGNS = [("capstone", 13, 1), ("smallest feasible", 51, 3), ("recommended", 85, 3)]


def hottest_surface(d: Design, M=40):
    """Rate d with variable properties; return (result, hottest miscella-side
    surface temperature in C, hottest bulk miscella temperature in C)."""
    r = rate_variable(d, M=M)
    T, h, kind = r["T"], r["h"], r["kind"]
    Tc = 0.5 * (T[:, :-1] + T[:, 1:])                # cell averages
    t_max = -np.inf
    for c in range(len(kind)):
        if kind[c] != "c":
            continue
        for i in (c - 1, c + 1):                    # neighbouring hot channels
            if not 0 <= i < len(kind):
                continue
            U = overall_U(h[i], h[c], d)            # per cell
            q = U * (Tc[i] - Tc[c])                  # W/m2, hot -> cold positive
            t_max = max(t_max, float(np.max(Tc[c] + np.maximum(q, 0) / h[c])))
    t_bulk = float(np.max(T[[j for j, k in enumerate(kind) if k == "c"]]))
    return r, t_max, t_bulk


def main():
    p_atm = 101.325e3
    print(f"Hexane normal boiling point: "
          f"{68.73:.2f} C -> p_sat {properties.hexane_vapour_pressure(68.73)/1e3:.1f} kPa")
    print(f"Miscella at the {T_C_TARGET:.0f} C target boils below "
          f"{properties.miscella_bubble_pressure(T_C_TARGET)/1e3:.0f} kPa\n")
    rows = []
    for name, n, P in DESIGNS:
        for state, foul in (("fouled", 1.0), ("clean", 0.0)):
            base = Design(n_plates=n, passes_h=P, passes_c=P)
            d = replace(base, R_f_h=foul * base.R_f_h, R_f_c=foul * base.R_f_c)
            r, t_s, t_b = hottest_surface(d)
            p_out = properties.miscella_bubble_pressure(t_s)
            rows.append(dict(
                design=f"{name}, {P} pass, {n} plates", state=state,
                T_c_out_C=round(r["T_c_out"], 2), T_bulk_max_C=round(t_b, 2),
                T_surface_max_C=round(t_s, 2),
                p_bubble_outlet_kPa=round(properties.miscella_bubble_pressure(r["T_c_out"]) / 1e3, 1),
                p_out_min_kPa_abs=round(p_out / 1e3, 1),
                dP_cold_kPa=round(r["dP_c"] / 1e3, 1),
                p_in_min_kPa_abs=round((p_out + r["dP_c"]) / 1e3, 1),
                p_in_min_kPa_gauge=round((p_out + r["dP_c"] - p_atm) / 1e3, 1)))
    print(f"{'design':<38}{'state':<8}{'out C':>7}{'surf max C':>11}"
          f"{'p_out min':>11}{'p_in min':>10}  (kPa abs)")
    for w in rows:
        print(f"{w['design']:<38}{w['state']:<8}{w['T_c_out_C']:7.1f}{w['T_surface_max_C']:11.1f}"
              f"{w['p_out_min_kPa_abs']:11.0f}{w['p_in_min_kPa_abs']:10.0f}")
    Path("results").mkdir(exist_ok=True)
    with open("results/boiling.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print("\nSaved results/boiling.csv")


if __name__ == "__main__":
    main()

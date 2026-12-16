"""
capstone_check.py
Why did the capstone's hand calculation accept 13 plates when the model says
they deliver only 64 % of the duty? This script puts the two on the same
footing with the capstone's own constant properties and correlations.

It computes, for the required duty:
  - the UA needed (log-mean temperature difference, pure counterflow);
  - the area that UA needs at the U the correlations actually give;
  - the U that 13 plates would need, under either area convention
    (N - 2 heat-transfer plates, as in the model, or all N plates);
  - the effect of the two differences we found in the hand calculation:
    the omitted wall resistance and the port loss multiplied by plates
    instead of passes.

Run:  python capstone_check.py      saves results/capstone_check.csv
"""
import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from inputs import Design, HOT, COLD, T_C_TARGET
from phe import film_coefficient, overall_U, pressure_drop, rate_lumped, rate_distributed


def main():
    d = Design()                                      # 13 plates, 1:1 pass
    Q = COLD.C * (T_C_TARGET - COLD.T_in)
    T_h_out = HOT.T_in - Q / HOT.C
    dT1, dT2 = HOT.T_in - T_C_TARGET, T_h_out - COLD.T_in
    lmtd = (dT1 - dT2) / np.log(dT1 / dT2)
    UA = Q / lmtd

    n_ch = (d.n_plates - 1) / 2
    h_h = film_coefficient(HOT, d, n_ch)[2]
    h_c = film_coefficient(COLD, d, n_ch)[2]
    U = overall_U(h_h, h_c, d)
    U_no_wall = 1 / (1 / h_h + 1 / h_c + d.R_f_h + d.R_f_c)

    plate = d.W * d.L
    A_model, A_all = d.area, d.n_plates * plate
    A_need = UA / U
    lump, dist = rate_lumped(d), rate_distributed(d)
    dp_passes = dist["dP_c"]
    u_port = COLD.m / (COLD.rho * np.pi * d.d_port**2 / 4)
    port_one = 1.3 * COLD.rho * u_port**2 / 2
    dp_plates = dp_passes + port_one * (d.n_plates - 1)   # port loss x 13 instead of x 1

    rows = [
        ("required duty (10 -> 70 C)", Q / 1e3, "kW"),
        ("hot-water outlet at that duty", T_h_out, "C"),
        ("log-mean temperature difference", lmtd, "K"),
        ("UA needed", UA / 1e3, "kW/K"),
        ("film coefficient, hot water", h_h, "W/m2 K"),
        ("film coefficient, miscella", h_c, "W/m2 K"),
        ("U from the correlations (13 plates)", U, "W/m2 K"),
        ("U without the wall resistance", U_no_wall, "W/m2 K"),
        ("area needed at that U", A_need, "m2"),
        ("plates needed at that U (N - 2 convention)", A_need / plate + 2, "-"),
        ("area of 13 plates, N - 2 convention (model)", A_model, "m2"),
        ("area of 13 plates, all-plates convention", A_all, "m2"),
        ("U needed for 13 plates, N - 2 convention", UA / A_model, "W/m2 K"),
        ("U needed for 13 plates, all-plates convention", UA / A_all, "W/m2 K"),
        ("duty of 13 plates, epsilon-NTU", lump["Q"] / 1e3, "kW"),
        ("duty of 13 plates, distributed model", dist["Q"] / 1e3, "kW"),
        ("miscella outlet, distributed model", dist["T_c_out"], "C"),
        ("cold dP, port loss x passes (model)", dp_passes / 1e3, "kPa"),
        ("cold dP, port loss x plates (capstone)", dp_plates / 1e3, "kPa"),
    ]
    for name, v, unit in rows:
        print(f"{name:<48}{v:10.1f}  {unit}")
    Path("results").mkdir(exist_ok=True)
    with open("results/capstone_check.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "value", "unit"])
        w.writerows([(n, round(v, 3), u) for n, v, u in rows])
    print("\nSaved results/capstone_check.csv")


if __name__ == "__main__":
    main()

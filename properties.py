"""
properties.py
Temperature-dependent properties for the variable-property model, and the
hexane vapour pressure used for the boiling check.

Each property function takes temperature T (deg C, float or array) and returns
a dict with rho (kg/m3), cp (J/kg K), mu (Pa s) and k (W/m K).

One property basis is used throughout: miscella of 7 wt% rice bran oil in
hexane, the plant's mass-balance figure. Where the team has its own data
(Christina's notebooks), those data are used. The constant-property model in
inputs.py keeps the capstone's values (Tables 9.1-9.2) on purpose, so that it
reproduces the capstone calculation it is checking.

  Water (standard correlations)
    mu   Vogel form, mu = 2.414e-5 * 10^(247.8 / (T_K - 140))  (1.00 mPa s at 20 C)
    rho  Thiesen et al. (1900) fit, as tabulated in Perry's
    k    quadratic fit to IAPWS values, 0.598 at 20 C, 0.670 at 80 C
    cp   4180 J/kg K (varies < 1 % over 10-90 C)

  n-Hexane
    mu   Andrade fit through 0.300 mPa s at 25 C and 0.235 at 50 C (Anton Paar
         viscosity table); gives 0.40 at 0 C
    cp   2270 J/kg K at 25 C (NIST WebBook liquid Cp 195.6 J/mol K), +4.5 per K
    k    0.120 W/m K at 25 C, -0.00035 per K
    p_sat  Antoine equation, NIST WebBook (Williamham, Taylor et al. 1945):
         log10(P/bar) = 4.00266 - 1171.53 / (T_K - 48.784), fitted 286-343 K;
         extrapolated above 69.5 C (agrees within 1 % with Lange's mmHg
         constants, which extend to 92 C)

  Rice bran oil
    mu   Arrhenius fit to measured viscosities at 26, 38 and 50 C (Fasina et
         al. 2006, Table 2), from Viscosity Estimation.ipynb:
         mu [mPa s] = 0.00241194 exp(3023.52 / T_K); extrapolated outside 26-50 C
    cp   1900 + 2.5 T;  k 0.170 - 0.0002 T  (typical vegetable-oil values; ASSUMED)
    M    880 g/mol (typical triglyceride; ASSUMED; only used for vapour pressure)

  Miscella, 7 wt% oil (W_OIL)
    rho  linear fit to Magne, Durr & Skau (1953) rice bran oil-commercial hexane
         densities at 10, 25 and 40 C, interpolated to 7 wt%, from
         Density Change by Temperature.ipynb: rho = 714.50 - 0.8408 T;
         extrapolated above 40 C
    mu   from pure hexane and pure oil by the log-mixing (Arrhenius/Kendall)
         rule on mass fraction, ln mu = (1-w) ln mu_hex + w ln mu_oil.
         ASSUMED: no measured miscella viscosity is available. It gives
         0.37 mPa s at 40 C, below the capstone's 0.51; the sensitivity study
         shows viscosity barely affects the results.
    cp, k  mass-weighted from hexane and oil
    p_bubble  Raoult's law with the oil non-volatile: x_hexane p_sat,hexane
"""
import numpy as np
from scipy.optimize import brentq

W_OIL = 0.07         # oil mass fraction in the miscella (plant mass balance)
M_HEXANE = 86.18     # g/mol
M_OIL = 880.0        # g/mol, typical triglyceride (assumed)


def water(T):
    T = np.asarray(T, dtype=float)
    TK = T + 273.15
    return dict(
        rho=1000 * (1 - (T + 288.94) / (508929.2 * (T + 68.13)) * (T - 3.98) ** 2),
        cp=np.full_like(T, 4180.0),
        mu=2.414e-5 * 10 ** (247.8 / (TK - 140.0)),
        k=0.5706 + 1.756e-3 * T - 6.46e-6 * T ** 2,
    )


def hexane(T):
    T = np.asarray(T, dtype=float)
    TK = T + 273.15
    B = np.log(0.300 / 0.235) / (1 / 298.15 - 1 / 323.15)
    return dict(
        rho=654.8 - 0.93 * (T - 25),
        cp=2270.0 + 4.5 * (T - 25),
        mu=0.300e-3 * np.exp(B * (1 / TK - 1 / 298.15)),
        k=0.120 - 0.00035 * (T - 25),
    )


def rice_bran_oil(T):
    T = np.asarray(T, dtype=float)
    TK = T + 273.15
    return dict(
        rho=916.0 - 0.65 * (T - 25),
        cp=1900.0 + 2.5 * T,
        mu=0.00241194433e-3 * np.exp(3023.516883 / TK),
        k=0.170 - 0.0002 * T,
    )


def miscella_mix(T, w):
    """Hexane-oil miscella with oil mass fraction w. Density is the measured
    7 wt% fit, so it is valid only for w = W_OIL."""
    T = np.asarray(T, dtype=float)
    h, o = hexane(T), rice_bran_oil(T)
    return dict(
        rho=714.497858 - 0.840803 * T,
        cp=(1 - w) * h["cp"] + w * o["cp"],
        mu=np.exp((1 - w) * np.log(h["mu"]) + w * np.log(o["mu"])),
        k=(1 - w) * h["k"] + w * o["k"],
    )


def miscella(T):
    return miscella_mix(T, W_OIL)


def hexane_vapour_pressure(T):
    """Vapour pressure of n-hexane (Pa), Antoine equation (NIST WebBook)."""
    TK = np.asarray(T, dtype=float) + 273.15
    return 1e5 * 10 ** (4.00266 - 1171.53 / (TK - 48.784))


def hexane_mole_fraction(w=W_OIL):
    """Mole fraction of hexane in the miscella."""
    n_hex, n_oil = (1 - w) / M_HEXANE, w / M_OIL
    return n_hex / (n_hex + n_oil)


def miscella_bubble_pressure(T, w=W_OIL):
    """Pressure (Pa) below which the miscella starts to boil at T: Raoult's
    law, with the oil treated as non-volatile."""
    return hexane_mole_fraction(w) * hexane_vapour_pressure(T)


def constant(stream):
    """Property function returning a Stream's constant values (for checks)."""
    def f(T):
        T = np.asarray(T, dtype=float)
        return dict(rho=np.full_like(T, stream.rho), cp=np.full_like(T, stream.cp),
                    mu=np.full_like(T, stream.mu), k=np.full_like(T, stream.k))
    return f


if __name__ == "__main__":
    print(f"Oil mass fraction: {W_OIL:.3f} (hexane mole fraction {hexane_mole_fraction():.4f})")
    print(f"{'T (C)':>6} | {'miscella mu (mPa s)':>20} {'rho':>6} {'cp':>6} {'k':>6} | "
          f"{'water mu (mPa s)':>17} {'rho':>6} {'k':>6}")
    for T in (10, 25, 40, 55, 70, 90):
        m, w = miscella(T), water(T)
        print(f"{T:6.0f} | {m['mu']*1e3:20.3f} {m['rho']:6.0f} {m['cp']:6.0f} {m['k']:6.3f} | "
              f"{w['mu']*1e3:17.3f} {w['rho']:6.0f} {w['k']:6.3f}")

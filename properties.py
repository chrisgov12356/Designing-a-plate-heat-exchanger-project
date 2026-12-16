"""
properties.py
Temperature-dependent properties for the variable-property model.

Each function takes temperature T (deg C, float or array) and returns a dict
with rho (kg/m3), cp (J/kg K), mu (Pa s) and k (W/m K).

PROVISIONAL DATA. Water uses standard correlations. The miscella values are
approximate literature values plus a mixing rule, calibrated to the
capstone's viscosity; they are a placeholder until the team's property data
and uncertainty table replace them. Sources and assumptions:

  Water
    mu   Vogel form, mu = 2.414e-5 * 10^(247.8 / (T_K - 140))  (gives 1.00 mPa s at 20 C)
    rho  Thiesen et al. (1900) fit, as tabulated in Perry's
    k    quadratic fit to IAPWS values, 0.598 at 20 C, 0.670 at 80 C
    cp   4180 J/kg K (varies < 1 % over 10-90 C)

  n-Hexane
    mu   Andrade fit through 0.300 mPa s at 25 C and 0.235 at 50 C (Anton Paar
         viscosity table); gives 0.40 at 0 C, matching the 0.401 tabulated on
         Wikipedia's hexane data page
    rho  654.8 kg/m3 at 25 C, -0.93 kg/m3 per K
    cp   2270 J/kg K at 25 C (NIST WebBook liquid Cp 195.6 J/mol K), +4.5 per K
    k    0.120 W/m K at 25 C, -0.00035 per K

  Rice bran oil
    mu   39.8 mPa s at 38 C (rheology study of vegetable oils), Arrhenius
         temperature dependence with B = Ea/R = 3300 K (Ea about 27 kJ/mol,
         typical of vegetable oils; ASSUMED)
    rho  916 kg/m3 at 25 C, -0.65 per K;  cp 1900 + 2.5 T;  k 0.170 - 0.0002 T
         (typical vegetable-oil values; ASSUMED)

  Miscella (hexane + oil, oil mass fraction w)
    mu   log-mixing rule on mass fraction, ln mu = (1-w) ln mu_hex + w ln mu_oil
    rho  ideal mixing of specific volumes; cp and k mass-weighted
    w    calibrated so mu_mix(40 C) equals the capstone's 0.51 mPa s (40 C is the
         mean of the 10 C inlet and 70 C target). The resulting density, cp and k
         agree with the capstone's constant values to within about 4 %.
"""
import numpy as np
from scipy.optimize import brentq

from inputs import COLD

T_REF_MISCELLA = 40.0   # deg C, calibration temperature for the oil fraction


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
        mu=39.8e-3 * np.exp(3300.0 * (1 / TK - 1 / 311.15)),
        k=0.170 - 0.0002 * T,
    )


def miscella_mix(T, w):
    """Hexane-oil miscella with oil mass fraction w."""
    h, o = hexane(T), rice_bran_oil(T)
    return dict(
        rho=1 / ((1 - w) / h["rho"] + w / o["rho"]),
        cp=(1 - w) * h["cp"] + w * o["cp"],
        mu=np.exp((1 - w) * np.log(h["mu"]) + w * np.log(o["mu"])),
        k=(1 - w) * h["k"] + w * o["k"],
    )


def calibrate_oil_fraction(mu_target=COLD.mu, T_ref=T_REF_MISCELLA):
    """Oil mass fraction that gives mu_target at T_ref."""
    return brentq(lambda w: miscella_mix(T_ref, w)["mu"] - mu_target, 0.0, 0.9)


W_OIL = calibrate_oil_fraction()


def miscella(T):
    return miscella_mix(T, W_OIL)


def constant(stream):
    """Property function returning a Stream's constant values (for checks)."""
    def f(T):
        T = np.asarray(T, dtype=float)
        return dict(rho=np.full_like(T, stream.rho), cp=np.full_like(T, stream.cp),
                    mu=np.full_like(T, stream.mu), k=np.full_like(T, stream.k))
    return f


if __name__ == "__main__":
    print(f"Calibrated oil mass fraction: {W_OIL:.3f}")
    print(f"{'T (C)':>6} | {'miscella mu (mPa s)':>20} {'rho':>6} {'cp':>6} {'k':>6} | "
          f"{'water mu (mPa s)':>17} {'rho':>6} {'k':>6}")
    for T in (10, 25, 40, 55, 70, 90):
        m, w = miscella(T), water(T)
        print(f"{T:6.0f} | {m['mu']*1e3:20.3f} {m['rho']:6.0f} {m['cp']:6.0f} {m['k']:6.3f} | "
              f"{w['mu']*1e3:17.3f} {w['rho']:6.0f} {w['k']:6.3f}")

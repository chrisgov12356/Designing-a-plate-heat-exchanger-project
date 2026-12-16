"""
phe_variable.py
Distributed (channel-by-channel) rating with temperature-dependent properties.

Same channel layout, grid and cell energy balance as phe.rate_distributed, but
density, cp, viscosity and conductivity are evaluated in every cell at the
local bulk temperature. Film coefficients, U and cp therefore vary along each
channel and from channel to channel, and the system becomes nonlinear. It is
solved by Picard iteration: freeze the properties at the current temperature
field, solve the (linear) sparse system, update the properties, repeat until
the largest temperature change is below tol.

Energy is conserved exactly at convergence:
  - cp in each cell is evaluated at the cell-average temperature. For cp linear
    in T this equals the secant (H(T2) - H(T1)) / (T2 - T1), so the cell balance
    is an exact enthalpy balance.
  - Mixing at pass outlets conserves enthalpy, not temperature.

Cross-checked against scipy.integrate.solve_bvp for a single pass (test_model.py).
"""
import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.optimize import brentq
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from inputs import Design, HOT, COLD
from phe import channel_layout, overall_U, rate_distributed, RE_REF
import properties


def film_h(props, m_ch, d: Design):
    """Film coefficient (W/m2 K), velocity and Re from local properties.

    props: dict of arrays; m_ch: mass flow through one channel (kg/s).
    Same correlation as phe.film_coefficient."""
    u = m_ch / (props["rho"] * d.A_c)
    Re = props["rho"] * u * d.D_e / props["mu"]
    Pr = props["cp"] * props["mu"] / props["k"]
    Nu = d.nu_mult * 0.26 * RE_REF**0.65 * (Re / RE_REF) ** d.re_exp * Pr**0.4
    return Nu * props["k"] / d.D_e, u, Re


def enthalpy(props, T0, T1):
    """Specific enthalpy change from T0 to T1 (J/kg)."""
    return quad(lambda T: float(props(T)["cp"]), T0, T1)[0]


def mixed_temperature(props, temps):
    """Temperature whose enthalpy is the mean of equal-mass streams at temps."""
    t_ref = min(temps)
    h_mean = np.mean([enthalpy(props, t_ref, t) for t in temps])
    if max(temps) - t_ref < 1e-12:
        return t_ref
    return brentq(lambda T: enthalpy(props, t_ref, T) - h_mean, t_ref, max(temps))


def pressure_drop_var(props, m_stream, d: Design, pass_T, counts):
    """Pressure drop (Pa): friction per pass at that pass's mean temperature,
    plus port losses, as in phe.pressure_drop."""
    dp = 0.0
    for Tp, n in zip(pass_T, counts):
        p = props(Tp)
        u = m_stream / (p["rho"] * d.A_c * n)
        Re = p["rho"] * u * d.D_e / p["mu"]
        dp += 8 * 0.6 * Re**-0.3 * (d.L / d.D_e) * p["rho"] * u**2 / 2
        u_port = m_stream / (p["rho"] * np.pi * d.d_port**2 / 4)
        dp += 1.3 * p["rho"] * u_port**2 / 2
    return float(dp)


def rate_variable(d: Design, hot=HOT, cold=COLD, hot_props=properties.water,
                  cold_props=properties.miscella, M=40, tol=1e-6, max_iter=60, relax=1.0):
    """Rate a design with temperature-dependent properties.

    hot / cold give mass flow and inlet temperature; hot_props / cold_props give
    properties as functions of temperature. Returns the same keys as
    phe.rate_distributed, plus iterations and the property fields."""
    kind, pass_of, direction = channel_layout(d)
    n_ch = len(kind)
    streams = {"h": hot, "c": cold}
    props = {"h": hot_props, "c": cold_props}
    P = {"h": d.passes_h, "c": d.passes_c}
    members = {(s, p): [j for j in range(n_ch) if kind[j] == s and pass_of[j] == p]
               for s in "hc" for p in range(P[s])}
    m_ch = np.array([streams[kind[j]].m / len(members[(kind[j], pass_of[j])])
                     for j in range(n_ch)])

    dx, N = d.L / M, M + 1
    idx = lambda j, k: j * N + k
    inlet = lambda j: 0 if direction[j] > 0 else M
    outlet = lambda j: M if direction[j] > 0 else 0
    nbrs = [[i for i in (j - 1, j + 1) if 0 <= i < n_ch] for j in range(n_ch)]

    T = rate_distributed(d, hot, cold, M=M)["T"]       # constant-property start
    mix_corr = {}                                       # T_mixed - mean(T_out), per pass inlet
    for it in range(1, max_iter + 1):
        Tcell = 0.5 * (T[:, :-1] + T[:, 1:])           # (n_ch, M) cell averages
        cp = np.zeros_like(Tcell)
        h = np.zeros_like(Tcell)
        for j in range(n_ch):
            pj = props[kind[j]](Tcell[j])
            cp[j] = pj["cp"]
            h[j] = film_h(pj, m_ch[j], d)[0]

        A = lil_matrix((n_ch * N, n_ch * N))
        rhs = np.zeros(n_ch * N)
        row = 0
        for j in range(n_ch):
            s = kind[j]
            for k in range(M):
                mc = m_ch[j] * cp[j, k] * direction[j]
                A[row, idx(j, k + 1)] += mc
                A[row, idx(j, k)] -= mc
                for i in nbrs[j]:
                    hh, hc = (h[j, k], h[i, k]) if s == "h" else (h[i, k], h[j, k])
                    UWdx = overall_U(hh, hc, d) * d.W * dx
                    for kk in (k, k + 1):
                        A[row, idx(i, kk)] -= 0.5 * UWdx
                        A[row, idx(j, kk)] += 0.5 * UWdx
                row += 1
            A[row, idx(j, inlet(j))] = 1.0
            p = pass_of[j]
            if p == 0:
                rhs[row] = streams[s].T_in
            else:
                prev = members[(s, p - 1)]
                for i in prev:
                    A[row, idx(i, outlet(i))] -= 1.0 / len(prev)
                rhs[row] = mix_corr.get((s, p), 0.0)
            row += 1

        T_new = spsolve(A.tocsr(), rhs).reshape(n_ch, N)
        change = np.abs(T_new - T).max()
        T = T + relax * (T_new - T)
        # enthalpy-conserving mixing correction for the next iteration
        for s in "hc":
            for p in range(1, P[s]):
                outs = [T[i, outlet(i)] for i in members[(s, p - 1)]]
                mix_corr[(s, p)] = mixed_temperature(props[s], outs) - np.mean(outs)
        if change < tol:
            break
    else:
        raise RuntimeError(f"rate_variable did not converge in {max_iter} iterations "
                           f"(last change {change:.2e} K)")

    def mixed_outlet(s):
        return mixed_temperature(props[s], [T[i, outlet(i)] for i in members[(s, P[s] - 1)]])

    T_c_out, T_h_out = mixed_outlet("c"), mixed_outlet("h")
    Q_c = cold.m * enthalpy(cold_props, cold.T_in, T_c_out)
    Q_h = hot.m * enthalpy(hot_props, T_h_out, hot.T_in)
    counts = {s: [len(members[(s, p)]) for p in range(P[s])] for s in "hc"}
    pass_T = {s: [float(T[members[(s, p)]].mean()) for p in range(P[s])] for s in "hc"}
    return dict(Q=Q_c, balance_error=abs(Q_c - Q_h) / Q_c, T_c_out=T_c_out, T_h_out=T_h_out,
                T=T, kind=kind, x=np.linspace(0, d.L, N), iterations=it,
                channels_per_pass=counts, h=h, cp=cp,
                dP_h=pressure_drop_var(hot_props, hot.m, d, pass_T["h"], counts["h"]),
                dP_c=pressure_drop_var(cold_props, cold.m, d, pass_T["c"], counts["c"]))


def rate_bvp_single_pass(d: Design, hot=HOT, cold=COLD, hot_props=properties.water,
                         cold_props=properties.miscella, n_nodes=200):
    """Independent check: ideal two-stream counterflow (1 pass) as a boundary-value
    problem, solved with scipy.integrate.solve_bvp. Hot enters at x = 0, cold at x = L.
    Every plate is treated as interior (no end-channel effect)."""
    assert d.passes_h == d.passes_c == 1
    n_side = (d.n_plates - 1) / 2                 # channels per stream
    area_per_m = (d.n_plates - 2) * d.W            # heat-transfer area per metre of length

    def U_of(Th, Tc):
        ph, pc = hot_props(Th), cold_props(Tc)
        hh = film_h(ph, hot.m / n_side, d)[0]
        hc = film_h(pc, cold.m / n_side, d)[0]
        return overall_U(hh, hc, d), ph["cp"], pc["cp"]

    def f(x, y):
        Th, Tc = y
        U, cph, cpc = U_of(Th, Tc)
        q = U * area_per_m * (Th - Tc)            # W per metre
        return np.vstack([-q / (hot.m * cph), -q / (cold.m * cpc)])

    def bc(ya, yb):
        return np.array([ya[0] - hot.T_in, yb[1] - cold.T_in])

    x = np.linspace(0, d.L, n_nodes)
    guess = np.vstack([np.linspace(hot.T_in, hot.T_in - 30, n_nodes),
                       np.linspace(cold.T_in + 30, cold.T_in, n_nodes)])
    sol = solve_bvp(f, bc, x, guess, tol=1e-6, max_nodes=10000)
    if not sol.success:
        raise RuntimeError(sol.message)
    T_c_out = sol.sol(0.0)[1]
    return dict(Q=cold.m * enthalpy(cold_props, cold.T_in, T_c_out), T_c_out=T_c_out,
                T_h_out=sol.sol(d.L)[0], sol=sol)


if __name__ == "__main__":
    from phe import rate_distributed
    print(f"Oil mass fraction (calibrated): {properties.W_OIL:.3f}\n")
    print(f"{'design':<22}{'model':<10}{'duty kW':>9}{'misc out C':>12}{'dP hot':>9}{'dP cold':>9}{'iter':>6}")
    for n, P in ((13, 1), (59, 2), (49, 3)):
        d = Design(n_plates=n, passes_h=P, passes_c=P)
        rc, rv = rate_distributed(d), rate_variable(d)
        for lab, r in (("constant", rc), ("variable", rv)):
            print(f"{f'{P} pass, {n} plates':<22}{lab:<10}{r['Q']/1e3:9.1f}{r['T_c_out']:12.2f}"
                  f"{r['dP_h']/1e3:9.1f}{r['dP_c']/1e3:9.1f}{r.get('iterations', ''):>6}")

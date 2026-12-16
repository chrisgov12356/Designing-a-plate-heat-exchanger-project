"""
phe.py
Thermal-hydraulic model of the gasketed plate heat exchanger.

Two rating methods (design and inlet streams in -> duty and outlets out):
  rate_lumped()      epsilon-NTU for ideal counterflow (fast check)
  rate_distributed() channel-by-channel finite-volume model in the style of
                     Gut & Pinto (2003), with pass-to-pass mixing

Correlations (Sinnott, Coulson & Richardson Vol. 6, as in the capstone):
  Nu = 0.26 Re^0.65 Pr^0.4,   j_f = 0.6 Re^-0.3
  dP = 8 j_f (L N_pass / D_e) rho u^2 / 2 + 1.3 (rho u_port^2 / 2) N_pass
"""
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from inputs import Stream, Design, HOT, COLD


def film_coefficient(s: Stream, d: Design, n_channels_per_pass: float):
    """Channel velocity, Reynolds number and film coefficient h (W/m2K)."""
    u = s.m / (s.rho * d.A_c * n_channels_per_pass)
    Re = s.rho * u * d.D_e / s.mu
    Nu = 0.26 * d.nu_scale * Re**d.re_exponent * s.Pr**0.4
    return u, Re, Nu * s.k / d.D_e


def overall_U(h_h, h_c, d: Design):
    return 1.0 / (1 / h_h + 1 / h_c + d.R_f_h + d.R_f_c + d.t / d.k_w)


def pressure_drop(s: Stream, d: Design, passes: int, n_channels_per_pass):
    u, Re, _ = film_coefficient(s, d, n_channels_per_pass)
    jf = 0.6 * d.friction_scale * Re**-0.3
    dp_channel = 8 * jf * (d.L * passes / d.D_e) * s.rho * u**2 / 2
    u_port = s.m / (s.rho * np.pi * d.d_port**2 / 4)
    dp_port = 1.3 * (s.rho * u_port**2 / 2) * passes
    return dp_channel + dp_port

def channel_layout(d: Design):
    """Return per-channel stream ('h'/'c'), pass index and flow direction.

    Channels alternate hot/cold starting with hot. Each stream's channels are
    split into contiguous passes, and each later pass reverses direction.
    Hot passes run left to right and cold passes right to left, so the
    arrangement is countercurrent both within channels and pass to pass.
    Unequal pass numbers are allowed but only equal ones are fully checked.
    """
    n_ch = d.n_plates - 1
    kind = ["h" if j % 2 == 0 else "c" for j in range(n_ch)]
    pass_of, direction = [0] * n_ch, [0] * n_ch
    # hot: passes laid out left to right, pass 0 flows +x, then alternate
    hot_idx = [j for j in range(n_ch) if kind[j] == "h"]
    for p, g in enumerate(np.array_split(np.array(hot_idx), d.passes_h)):
        for j in g:
            pass_of[j], direction[j] = p, (1 if p % 2 == 0 else -1)
    # cold: passes laid out right to left, so cold enters where hot leaves
    # (overall countercurrent). Pass 0 flows opposite to its hot neighbour.
    cold_idx = [j for j in range(n_ch) if kind[j] == "c"]
    groups = np.array_split(np.array(cold_idx), d.passes_c)[::-1]
    d0 = -direction[groups[0][0] - 1]
    for p, g in enumerate(groups):
        for j in g:
            pass_of[j], direction[j] = p, d0 * (1 if p % 2 == 0 else -1)
    return kind, pass_of, direction

def rate_lumped(d: Design, hot=HOT, cold=COLD):
    n_h = (d.n_plates - 1) / (2 * d.passes_h)
    n_c = (d.n_plates - 1) / (2 * d.passes_c)
    _, _, h_h = film_coefficient(hot, d, n_h)
    _, _, h_c = film_coefficient(cold, d, n_c)
    U = overall_U(h_h, h_c, d)
    Cmin, Cmax = min(hot.C, cold.C), max(hot.C, cold.C)
    Cr, NTU = Cmin / Cmax, U * d.area / Cmin
    eps = (1 - np.exp(-NTU * (1 - Cr))) / (1 - Cr * np.exp(-NTU * (1 - Cr)))
    Q = eps * Cmin * (hot.T_in - cold.T_in)
    return dict(Q=Q, U=U, NTU=NTU, eps=eps,
                T_c_out=cold.T_in + Q / cold.C, T_h_out=hot.T_in - Q / hot.C)

def rate_distributed(d: Design, hot=HOT, cold=COLD, M=40):
    """Solve the coupled channel energy balances on M cells per channel.

    For channel j and cell k (nodes k and k+1), with flow direction s_j:
        m_j cp_j s_j (T[j,k+1] - T[j,k]) =
            U W dx * sum_neighbours (Tbar_nb - Tbar_j),  Tbar = cell average
    Inlet node of each channel = stream inlet (first pass) or the mixed outlet
    of the previous pass. With constant properties the system is linear.
    """
    if M < 2 or int(M) != M:
        raise ValueError("M must be an integer >= 2")
    if d.n_plates < 3 or min(d.passes_h, d.passes_c) < 1:
        raise ValueError("Invalid plate or pass count")
    if (d.n_plates - 1)//2 < max(d.passes_h,d.passes_c):
        raise ValueError("Every pass needs at least one channel")
    kind, pass_of, direction = channel_layout(d)
    n_ch = len(kind)
    streams = {"h": hot, "c": cold}
    P = {"h": d.passes_h, "c": d.passes_c}
    members = {(s, p): [j for j in range(n_ch) if kind[j] == s and pass_of[j] == p]
               for s in "hc" for p in range(P[s])}

    # flow and film coefficient per channel (depends on its pass's channel count)
    m_ch, h_ch = np.zeros(n_ch), np.zeros(n_ch)
    for j in range(n_ch):
        s = streams[kind[j]]
        n = len(members[(kind[j], pass_of[j])])
        m_ch[j] = s.m / n
        h_ch[j] = film_coefficient(s, d, n)[2]

    dx, N = d.L / M, M + 1
    idx = lambda j, k: j * N + k
    inlet = lambda j: 0 if direction[j] > 0 else M
    outlet = lambda j: M if direction[j] > 0 else 0

    A = lil_matrix((n_ch * N, n_ch * N))
    rhs = np.zeros(n_ch * N)
    row = 0
    for j in range(n_ch):
        s = streams[kind[j]]
        mc = m_ch[j] * s.cp * direction[j]
        nbrs = [i for i in (j - 1, j + 1) if 0 <= i < n_ch]
        UWdx = {i: overall_U(*sorted_h(h_ch, j, i, kind), d) * d.W * dx for i in nbrs}
        for k in range(M):
            A[row, idx(j, k + 1)] += mc
            A[row, idx(j, k)] -= mc
            for i in nbrs:
                for kk in (k, k + 1):
                    A[row, idx(i, kk)] -= 0.5 * UWdx[i]
                    A[row, idx(j, kk)] += 0.5 * UWdx[i]
            row += 1
        # inlet boundary condition
        A[row, idx(j, inlet(j))] = 1.0
        p = pass_of[j]
        if p == 0:
            rhs[row] = s.T_in
        else:
            prev = members[(kind[j], p - 1)]
            for i in prev:
                A[row, idx(i, outlet(i))] -= 1.0 / len(prev)
        row += 1

    T = spsolve(A.tocsr(), rhs).reshape(n_ch, N)

    def mixed_outlet(s):
        last = members[(s, P[s] - 1)]
        return np.mean([T[i, outlet(i)] for i in last])

    T_c_out, T_h_out = mixed_outlet("c"), mixed_outlet("h")
    Q_c = cold.C * (T_c_out - cold.T_in)
    Q_h = hot.C * (hot.T_in - T_h_out)
    n_h = len(members[("h", 0)])
    n_c = len(members[("c", 0)])
    return dict(Q=Q_c, balance_error=abs(Q_c - Q_h) / max(abs(Q_c), abs(Q_h), 1.0),
                T_c_out=T_c_out, T_h_out=T_h_out, T=T, kind=kind,
                x=np.linspace(0, d.L, N),
                dP_h=sum(pressure_drop(hot, d, 1, len(members[("h",p)])) for p in range(P["h"])),
                dP_c=sum(pressure_drop(cold, d, 1, len(members[("c",p)])) for p in range(P["c"])))


def sorted_h(h_ch, j, i, kind):
    """Return (h_hot, h_cold) for the plate between channels j and i."""
    return (h_ch[j], h_ch[i]) if kind[j] == "h" else (h_ch[i], h_ch[j])

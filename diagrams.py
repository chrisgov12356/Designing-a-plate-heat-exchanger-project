"""
diagrams.py
Explanatory diagrams of the plate heat exchanger, all computed from the model:

  figures/diagrams_layout.png        plate stack, channels, passes, flow paths
  figures/diagrams_temperature.png   temperature map, every channel along the plate
  figures/diagrams_heat_flux.png     heat-flux map across every plate, and duty per plate
  figures/diagrams_pressure.png      pressure-drop breakdown and pressure along the flow path
  figures/diagrams_variable_properties.png  what temperature-dependent properties change
  figures/diagrams_design_map.png    cold-side dP over plate count x plate gap, with
                                     the 100 kPa and 70 C boundaries

Run:  py diagrams.py            (about 1 minute; the design map is the slow part)
      py diagrams.py --no-map   skip the design map
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle, FancyArrowPatch, Patch
from matplotlib.lines import Line2D

from inputs import Design, HOT, COLD, T_C_TARGET, DP_LIMIT
from phe import channel_layout, film_coefficient, overall_U, rate_distributed

# reference palette: hot = red slot, cold = blue slot, text inks, recessive grid
RED, BLUE, ORANGE = "#ec4647", "#257de0", "#f47230"
RED_TINT, BLUE_TINT = "#fbdada", "#d6e7fb"
INK, INK2, GRID, PLATE = "#191919", "#666666", "#e0e0e0", "#4d4d4d"
# single-hue sequential ramps (light -> dark)
SEQ_RED = LinearSegmentedColormap.from_list("seq_red", ["#fdecea", "#f5a3a0", "#ec4647", "#a8191b", "#5c0a0b"])
SEQ_BLUE = LinearSegmentedColormap.from_list("seq_blue", ["#e6f0fc", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"])
# diverging: blue (reversed flow) <- gray (zero) -> red (normal hot -> cold), equal steps per arm
DIVERGING = LinearSegmentedColormap.from_list("div", ["#1757ac", "#84b9f3", "#efefef", "#f5a3a0", "#a8191b"])

BEST = Design(n_plates=49, passes_h=3, passes_c=3)
ALT = Design(n_plates=59, passes_h=2, passes_c=2)
CONCEPT = Design(n_plates=19, passes_h=3, passes_c=3)   # small enough to draw every channel


def title(d):
    return f"{d.passes_h} pass, {d.n_plates} plates"


def style(ax, grid="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=8)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.6)
        ax.set_axisbelow(True)


def pass_members(d):
    kind, pass_of, direction = channel_layout(d)
    P = {"h": d.passes_h, "c": d.passes_c}
    members = {(s, p): [j for j in range(len(kind)) if kind[j] == s and pass_of[j] == p]
               for s in "hc" for p in range(P[s])}
    return kind, pass_of, direction, members


def plate_U(d, hot=HOT, cold=COLD):
    """Overall U (W/m2 K) of each heat-transfer plate, between channels j and j+1."""
    kind, pass_of, _, members = pass_members(d)
    s = {"h": hot, "c": cold}
    h = [film_coefficient(s[kind[j]], d, len(members[(kind[j], pass_of[j])]))[2]
         for j in range(len(kind))]
    U = []
    for j in range(len(kind) - 1):
        hh, hc = (h[j], h[j + 1]) if kind[j] == "h" else (h[j + 1], h[j])
        U.append(overall_U(hh, hc, d))
    return np.array(U)


# ------------------------------------------------------------------ 1. layout

def draw_stack(ax, d, detailed):
    """Channels as vertical strips (position along plate upwards), plates as lines."""
    kind, pass_of, direction, members = pass_members(d)
    n_ch, L = len(kind), d.L
    for j in range(n_ch):
        ax.add_patch(Rectangle((j, 0), 1, L, color=RED_TINT if kind[j] == "h" else BLUE_TINT, lw=0))
    for j in range(n_ch + 1):   # plates; the outer two are end plates
        end = j in (0, n_ch)
        ax.plot([j, j], [0, L], color=INK if end else PLATE, lw=2.2 if end else 0.8)
    # one arrow per channel (detailed) or per pass (compact)
    if detailed:
        for j in range(n_ch):
            y0, y1 = (0.25, L - 0.25) if direction[j] > 0 else (L - 0.25, 0.25)
            ax.add_patch(FancyArrowPatch((j + 0.5, y0), (j + 0.5, y1), arrowstyle="-|>",
                                         mutation_scale=9, lw=1.1,
                                         color=RED if kind[j] == "h" else BLUE))
    # pass connectors: header U-turns outside the stack, hot above/below further out
    for s, col, off in (("h", RED, 0.62), ("c", BLUE, 0.2)):
        P = d.passes_h if s == "h" else d.passes_c
        for p in range(P):
            g = members[(s, p)]
            lo, hi = min(g), max(g) + 1
            dirn = direction[g[0]]
            inlet_y, outlet_y = (0, L) if dirn > 0 else (L, 0)
            # header bar on both ends of the pass group
            for y, sgn in ((inlet_y, -1 if inlet_y == 0 else 1), (outlet_y, -1 if outlet_y == 0 else 1)):
                yy = y + sgn * off
                ax.plot([lo + 0.2, hi - 0.2], [yy, yy], color=col, lw=2.2, solid_capstyle="round")
            if p == 0:
                yy = inlet_y + (-1 if inlet_y == 0 else 1) * off
                ax.annotate(f"{'hot water' if s == 'h' else 'miscella'} in",
                            ((lo + hi) / 2, yy), xytext=(0, -14 if inlet_y == 0 else 10),
                            textcoords="offset points", ha="center", fontsize=8, color=INK)
            if p == P - 1:
                yy = outlet_y + (-1 if outlet_y == 0 else 1) * off
                ax.annotate(f"{'hot water' if s == 'h' else 'miscella'} out",
                            ((lo + hi) / 2, yy), xytext=(0, -14 if outlet_y == 0 else 10),
                            textcoords="offset points", ha="center", fontsize=8, color=INK)
            else:   # U-turn to the next pass: an elbow outside this stream's header
                g2 = members[(s, p + 1)]
                x1, x2 = (lo + hi) / 2, (min(g2) + max(g2) + 1) / 2
                sgn = -1 if outlet_y == 0 else 1
                yy, ye = outlet_y + sgn * off, outlet_y + sgn * (off + 0.17)
                ax.plot([x1, x1, x2], [yy, ye, ye], color=col, lw=1.3)
                ax.add_patch(FancyArrowPatch((x2, ye), (x2, yy), arrowstyle="-|>",
                                             mutation_scale=10, lw=1.3, color=col,
                                             shrinkA=0, shrinkB=0))
            if not detailed:
                ax.text((lo + hi) / 2, L * (0.62 if s == "h" else 0.38),
                        f"{'H' if s == 'h' else 'C'}{p + 1}", ha="center", va="center",
                        fontsize=10, color=col, fontweight="bold")
    ax.set_xlim(-1, n_ch + 1)
    ax.set_ylim(-1.15, L + 1.15)
    ax.set_yticks([0, L / 2, L], ["0", f"{L/2:g}", f"{L:g} m"])
    ax.set_xticks([])
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.spines["left"].set_bounds(0, L)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=8)
    ax.set_ylabel("position along plate", color=INK, fontsize=9)


def fig_layout(path):
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw=dict(width_ratios=[1, 1.6]))
    draw_stack(ax[0], CONCEPT, detailed=True)
    ax[0].set_title(f"How passes work: {title(CONCEPT)} (every channel drawn)",
                    color=INK, fontsize=10, loc="left")
    draw_stack(ax[1], BEST, detailed=False)
    ax[1].set_title(f"Smallest feasible design: {title(BEST)}. Hot pass H1 sits beside cold pass C3,\n"
                    "so hot water enters where the miscella leaves (countercurrent pass to pass)",
                    color=INK, fontsize=10, loc="left")
    handles = [Rectangle((0, 0), 1, 1, color=RED_TINT), Rectangle((0, 0), 1, 1, color=BLUE_TINT),
               plt.Line2D([], [], color=PLATE, lw=0.8), plt.Line2D([], [], color=INK, lw=2.2),
               plt.Line2D([], [], color=RED, lw=2.2), plt.Line2D([], [], color=BLUE, lw=2.2)]
    fig.legend(handles, ["hot-water channel", "miscella channel", "plate", "end plate",
                         "hot header / U-turn", "cold header / U-turn"],
               loc="lower center", ncol=6, frameon=False, fontsize=8)
    fig.suptitle("Plate stack seen from the side: channels alternate hot and cold; each stream "
                 "runs through its passes in series, reversing direction each pass",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ------------------------------------------------------------- 2. temperature

def pass_strip(ax, d, n_ch):
    """Mark hot/cold channels and pass boundaries above a channel-indexed map."""
    kind, pass_of, _, members = pass_members(d)
    for s, col, y in (("h", RED, 1.04), ("c", BLUE, 1.10)):
        P = d.passes_h if s == "h" else d.passes_c
        for p in range(P):
            g = members[(s, p)]
            ax.plot([min(g) / n_ch, (max(g) + 1) / n_ch], [y, y], transform=ax.transAxes,
                    color=col, lw=3, solid_capstyle="butt", clip_on=False)
            ax.text((min(g) + max(g) + 1) / 2 / n_ch, y + 0.012, f"{'H' if s == 'h' else 'C'}{p+1}",
                    transform=ax.transAxes, ha="center", va="bottom", fontsize=7, color=col)


def fig_temperature(path):
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw=dict(width_ratios=[1.5, 1]))
    r = rate_distributed(BEST, M=60)
    T, x, n_ch = r["T"], r["x"], r["T"].shape[0]
    im = ax[0].imshow(T.T, origin="lower", aspect="auto", cmap=SEQ_RED, vmin=10, vmax=90,
                      extent=(0, n_ch, 0, BEST.L), interpolation="nearest")
    ax[0].set(xlabel="channel number (across the stack)", ylabel="position along plate (m)")
    pass_strip(ax[0], BEST, n_ch)
    cb = fig.colorbar(im, ax=ax[0], pad=0.01)
    cb.set_label("temperature (°C)", color=INK, fontsize=9)
    cb.ax.tick_params(labelsize=8, colors=INK2)
    ax[0].set_title(f"{title(BEST)}: temperature in every channel\n"
                    "(stripes: hot and cold channels alternate)", color=INK, fontsize=10,
                    loc="left", pad=40)
    ax[0].tick_params(labelsize=8, colors=INK2, labelcolor=INK)

    # pass-averaged temperatures: how each stream steps through its passes
    _, _, direction, members = pass_members(BEST)
    for s, col, lab in (("h", RED, "hot water"), ("c", BLUE, "miscella")):
        P = BEST.passes_h if s == "h" else BEST.passes_c
        path_T = []
        for p in range(P):
            g = members[(s, p)]
            Tp = T[g].mean(axis=0)
            if direction[g[0]] < 0:
                Tp = Tp[::-1]
            path_T.append(Tp)
        s_path = np.concatenate([p * BEST.L + x for p in range(P)])
        ax[1].plot(s_path, np.concatenate(path_T), color=col, lw=2, label=lab)
        for p in range(1, P):
            ax[1].axvline(p * BEST.L, color=GRID, lw=0.8)
    ax[1].axhline(T_C_TARGET, color=INK, lw=0.8, ls="--")
    ax[1].text(0.02, T_C_TARGET + 1, "70 °C target", color=INK, fontsize=8)
    for p in range(BEST.passes_h):
        ax[1].text((p + 0.5) * BEST.L, 92, f"pass {p+1}", ha="center", fontsize=8, color=INK2)
    ax[1].set(xlabel="distance travelled by each stream (m)", ylabel="pass-average temperature (°C)",
              ylim=(5, 97))
    ax[1].set_title("Each stream along its own path through the passes", color=INK,
                    fontsize=10, loc="left", pad=40)
    ax[1].legend(frameon=False, fontsize=8, loc="center right")
    style(ax[1])
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ------------------------------------------------------------ 3. heat flux

def draw_zoom(ax, d, T, x, q, j0, j1):
    """Close-up of channels j0..j1-1: flow direction in each channel, temperature at
    each end, and arrows across each plate showing which way heat crosses and how much."""
    kind, pass_of, direction, _ = pass_members(d)
    L, qmax = d.L, np.abs(q).max()
    for j in range(j0, j1):
        hot = kind[j] == "h"
        ax.add_patch(Rectangle((j, 0), 1, L, color=RED_TINT if hot else BLUE_TINT, lw=0))
        col = RED if hot else BLUE
        up = direction[j] > 0
        y0, y1 = (0.08, L - 0.08) if up else (L - 0.08, 0.08)
        ax.add_patch(FancyArrowPatch((j + 0.5, y0), (j + 0.5, y1), arrowstyle="-|>",
                                     mutation_scale=16, lw=2.4, color=col))
        name = "hot water" if hot else "miscella"
        ax.text(j + 0.5, L + 0.26, f"{name}\npass {'H' if hot else 'C'}{pass_of[j] + 1} "
                f"{'↑' if up else '↓'}", ha="center", va="bottom", fontsize=8.5, color=col,
                fontweight="bold")
        # temperature where the fluid enters (tail) and leaves (head) this channel
        T_in, T_out = (T[j][0], T[j][-1]) if up else (T[j][-1], T[j][0])
        ax.text(j + 0.5, -0.1 if up else L + 0.1, f"in {T_in:.0f} °C", ha="center",
                va="top" if up else "bottom", fontsize=8, color=INK)
        ax.text(j + 0.5, L + 0.1 if up else -0.1, f"out {T_out:.0f} °C", ha="center",
                va="bottom" if up else "top", fontsize=8, color=INK)
    for j in range(j0, j1 + 1):
        ax.plot([j, j], [0, L], color=PLATE, lw=1.2)
    # heat arrows across each plate inside the window, at three heights
    for p in range(j0, j1 - 1):          # plate between channels p and p+1, at x = p+1
        hot_left = kind[p] == "h"
        for yy in (0.2 * L, 0.5 * L, 0.8 * L):
            k = int(round(yy / L * (len(x) - 1)))
            qq = q[p, k]
            to_right = (qq > 0) == hot_left   # heat moves from hot to cold when qq > 0
            xa, xb = (p + 0.7, p + 1.3) if to_right else (p + 1.3, p + 0.7)
            w = 0.6 + 4.0 * abs(qq) / qmax
            ax.add_patch(FancyArrowPatch((xa, yy), (xb, yy), arrowstyle="-|>",
                                         mutation_scale=6 + 9 * abs(qq) / qmax, lw=w,
                                         color=INK if qq > 0 else "#1757ac"))
    ax.set_xlim(j0 - 0.1, j1 + 0.1)
    for p in range(j0, j1 - 1):          # plate numbers under each plate line
        ax.text(p + 1, -0.33, f"plate {p + 1}", ha="center", va="top", fontsize=8, color=INK2)
    ax.set_ylim(-0.95, L + 0.75)
    ax.set_yticks([0, L / 2, L], ["0", f"{L/2:g}", f"{L:g} m"])
    ax.set_xticks([])
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=8, length=0)
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.spines["left"].set_bounds(0, L)
    ax.set_ylabel("position along plate", color=INK, fontsize=9)


def fig_heat_flux(path):
    r = rate_distributed(BEST, M=60)
    T, x, kind = r["T"], r["x"], r["kind"]
    U = plate_U(BEST)
    # flux through plate j (between channels j and j+1), hot -> cold positive, kW/m2
    q = np.array([U[j] * ((T[j] - T[j + 1]) if kind[j] == "h" else (T[j + 1] - T[j]))
                  for j in range(len(U))]) / 1e3
    n_pl = len(U)

    fig = plt.figure(figsize=(13, 10.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], width_ratios=[1.5, 1], hspace=0.45)
    az = fig.add_subplot(gs[0, :])
    ax = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]

    # zoom on 8 channels around the first pass boundary (plate 16)
    j0, j1 = 12, 20
    draw_zoom(az, BEST, T, x, q, j0, j1)
    az.set_title("Close-up of 8 channels (plates 13-19). Coloured arrows: which way each fluid flows. "
                 "Black arrows: heat crossing a plate,\nhot side → cold side (thicker = more heat). "
                 "Blue arrows on plate 16: heat flowing backwards, from warm miscella into cooled hot water",
                 color=INK, fontsize=10, loc="left", pad=6)
    bound = 15   # plate 16 sits between channels 15 and 16
    az.annotate("pass boundary: miscella in its LAST pass (C3, already warm)\n"
                "beside hot water in its SECOND pass (H2, already cooled)",
                (bound + 1, -0.45), xytext=(bound + 1, -0.62), ha="center", va="top",
                fontsize=8, color=INK, annotation_clip=False,
                arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.8))

    im = ax[0].imshow(q.T, origin="lower", aspect="auto", cmap=DIVERGING,
                      norm=TwoSlopeNorm(vmin=min(q.min(), -1), vcenter=0, vmax=q.max()),
                      extent=(0.5, n_pl + 0.5, 0, BEST.L), interpolation="nearest")
    ax[0].set(xlabel="heat-transfer plate number (across the stack)",
              ylabel="position along plate (m)")
    for j in np.where(q.min(axis=1) < 0)[0]:   # plates where heat flows backwards
        ax[0].annotate("heat flows back\n(cold → hot)", (j + 1, BEST.L * 0.97),
                       xytext=(j + 1, BEST.L * 1.08), ha="center", fontsize=7.5, color=INK,
                       annotation_clip=False,
                       arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    cb = fig.colorbar(im, ax=ax[0], pad=0.01)
    cb.set_label("local heat flux (kW/m²)\nred: hot → cold,  blue: reversed", color=INK, fontsize=9)
    cb.ax.tick_params(labelsize=8, colors=INK2)
    ax[0].tick_params(labelsize=8, colors=INK2, labelcolor=INK)
    ax[0].set_title(f"All plates: heat flux map ({title(BEST)})", color=INK, fontsize=10,
                    loc="left", pad=44)
    ax[0].annotate("", (12.5, -0.16 * BEST.L), xytext=(19.5, -0.16 * BEST.L), annotation_clip=False,
                   arrowprops=dict(arrowstyle="|-|", color=INK2, lw=1, mutation_scale=4))
    ax[0].text(16, -0.2 * BEST.L, "close-up above", ha="center", va="top", fontsize=7.5,
               color=INK2, clip_on=False)

    duty = np.trapezoid(q, x, axis=1) * BEST.W   # kW per plate
    ax[1].bar(np.arange(1, n_pl + 1), duty, width=0.8, color=RED, edgecolor="white", lw=0.5)
    for j in np.where(q.min(axis=1) < 0)[0]:
        ax[1].annotate("pass\nboundary", (j + 1, duty[j]), xytext=(0, 4), textcoords="offset points",
                       ha="center", fontsize=7.5, color=INK)
    ax[1].axhline(duty.mean(), color=INK, lw=0.8, ls="--")
    ax[1].text(n_pl, duty.mean(), f" mean {duty.mean():.1f} kW", color=INK, fontsize=8, va="bottom", ha="right")
    ax[1].set(xlabel="heat-transfer plate number", ylabel="duty through plate (kW)")
    ax[1].set_title(f"Duty per plate (total {duty.sum():.0f} kW)", color=INK, fontsize=10,
                    loc="left", pad=44)
    style(ax[1])
    fig.suptitle("Where the heat goes: most plates carry about 25 kW. At the two pass boundaries the "
                 "miscella's hottest pass sits next to a cooler hot-water pass, so those plates do little",
                 color=INK, fontsize=10.5, x=0.01, ha="left", y=0.955)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


# -------------------------------------------------------------- 4. pressure

def pressure_parts(s, d, counts):
    """Channel friction per pass and total port loss (kPa), as in phe.pressure_drop."""
    fr = []
    for n in counts:
        u, Re, _ = film_coefficient(s, d, n)
        fr.append(8 * 0.6 * Re**-0.3 * (d.L / d.D_e) * s.rho * u**2 / 2 / 1e3)
    u_port = s.m / (s.rho * np.pi * d.d_port**2 / 4)
    port = 1.3 * s.rho * u_port**2 / 2 / 1e3   # per pass
    return fr, port


def fig_pressure(path):
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.4), gridspec_kw=dict(width_ratios=[1, 1]))
    rows, labels = [], []
    for d in (BEST, ALT):
        r = rate_distributed(d, M=10)
        for side, s in (("cold", COLD), ("hot", HOT)):
            counts = r["channels_per_pass"]["c" if side == "cold" else "h"]
            fr, port = pressure_parts(s, d, counts)
            rows.append((fr, port, counts, d, s))
            labels.append(f"{title(d)}\n{side} side")
    y = np.arange(len(rows))[::-1]
    for yi, (fr, port, counts, d, s) in zip(y, rows):
        left = 0
        for p, f in enumerate(fr):
            ax[0].barh(yi, f, left=left, height=0.6, color=BLUE, edgecolor="white", lw=1.5)
            if f > 10:
                ax[0].text(left + f / 2, yi, f"pass {p+1}\n{counts[p]} ch", ha="center",
                           va="center", fontsize=6.5, color="white")
            left += f
        pt = port * len(fr)
        ax[0].barh(yi, pt, left=left, height=0.6, color=ORANGE, edgecolor="white", lw=1.5)
        total = left + pt
        x_lab = max(total, DP_LIMIT / 1e3 if total > 0.85 * DP_LIMIT / 1e3 else 0)
        ax[0].text(x_lab + 1.5, yi, f"{total:.1f} kPa", va="center", fontsize=8, color=INK)
    ax[0].axvline(DP_LIMIT / 1e3, color=INK, lw=0.9, ls="--")
    ax[0].text(DP_LIMIT / 1e3, y[0] + 0.45, " 100 kPa limit", fontsize=8, color=INK)
    ax[0].set_yticks(y, labels)
    ax[0].set(xlabel="pressure drop (kPa)", xlim=(0, 125))
    ax[0].legend([Patch(color=BLUE), Patch(color=ORANGE)],
                 ["channel friction (one segment per pass)", "port losses"],
                 frameon=False, fontsize=8, loc="lower right")
    ax[0].set_title("Pressure-drop breakdown", color=INK, fontsize=10, loc="left")
    style(ax[0], grid="x")

    # pressure along the cold stream's path: port loss at each pass entry, then friction
    for d, col in ((BEST, BLUE), (ALT, ORANGE)):
        counts = rate_distributed(d, M=10)["channels_per_pass"]["c"]
        fr, port = pressure_parts(COLD, d, counts)
        s_pts, p_pts, p_now = [0.0], [0.0], 0.0
        for k, f in enumerate(fr):
            p_now -= port; s_pts.append(k * d.L); p_pts.append(p_now)
            p_now -= f; s_pts.append((k + 1) * d.L); p_pts.append(p_now)
        ax[1].plot(s_pts, p_pts, color=col, lw=2, label=f"{title(d)}, miscella")
        ax[1].text(s_pts[-1], p_pts[-1], f"  {p_pts[-1]:.0f} kPa", color=INK, fontsize=8, va="center")
    ax[1].axhline(-DP_LIMIT / 1e3, color=INK, lw=0.9, ls="--")
    ax[1].text(0.05, -DP_LIMIT / 1e3 + 2, "limit (−100 kPa)", fontsize=8, color=INK)
    ax[1].set(xlabel="distance travelled by the miscella (m)",
              ylabel="pressure relative to inlet (kPa)", xlim=(-0.1, 5.4), ylim=(-110, 5))
    ax[1].legend(frameon=False, fontsize=8, loc="upper right")
    ax[1].set_title("Pressure along the miscella path (vertical steps: port losses)",
                    color=INK, fontsize=10, loc="left")
    style(ax[1])
    fig.suptitle("More passes: fewer channels per pass, faster flow, longer path - "
                 "so friction rises steeply", color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ------------------------------------------------------------ 5. design map

def _map_point(args):
    P, n, b = args
    r = rate_distributed(replace(Design(), n_plates=n, passes_h=P, passes_c=P, b=b), M=10)
    return r["T_c_out"], r["dP_c"] / 1e3, r["dP_h"] / 1e3


def fig_design_map(path, workers=os.cpu_count() or 1):
    plates = np.arange(21, 142, 4)
    gaps = np.arange(2.0, 5.01, 0.25) * 1e-3
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.4), sharey=True)
    norm = LogNorm(1, 1000)
    for k, P in enumerate((1, 2, 3)):
        jobs = [(P, n, b) for b in gaps for n in plates]
        with ProcessPoolExecutor(workers) as ex:
            out = np.array(list(ex.map(_map_point, jobs, chunksize=8)))
        Tc = out[:, 0].reshape(len(gaps), len(plates))
        dPc = out[:, 1].reshape(len(gaps), len(plates))
        X, Y = np.meshgrid(plates, gaps * 1e3)
        im = ax[k].pcolormesh(X, Y, np.clip(dPc, 1, 1000), cmap=SEQ_BLUE, norm=norm, shading="nearest")
        ok = (Tc >= T_C_TARGET) & (dPc <= DP_LIMIT / 1e3) & (out[:, 2].reshape(Tc.shape) <= DP_LIMIT / 1e3)
        ax[k].pcolormesh(X, Y, np.where(ok, np.nan, 1.0), cmap=LinearSegmentedColormap.from_list(
            "fade", ["white", "white"]), alpha=0.65, shading="nearest")
        ax[k].contour(X, Y, dPc, levels=[DP_LIMIT / 1e3], colors=INK, linewidths=1.4)
        ax[k].contour(X, Y, Tc, levels=[T_C_TARGET], colors=ORANGE, linewidths=1.8, linestyles="--")
        for d, mk in ((BEST, "o"), (ALT, "s")):
            if d.passes_c == P:
                ax[k].plot(d.n_plates, d.b * 1e3, mk, ms=8, color="white", mec=INK, mew=1.5)
                ax[k].annotate(title(d), (d.n_plates, d.b * 1e3), xytext=(6, 6),
                               textcoords="offset points", fontsize=8, color=INK)
        ax[k].set_title(f"{P} pass{'es' if P > 1 else ''}", color=INK, fontsize=10, loc="left")
        ax[k].set_xlabel("number of plates", color=INK, fontsize=9)
        ax[k].tick_params(labelsize=8, colors=INK2, labelcolor=INK)
    ax[0].set_ylabel("plate gap (mm)", color=INK, fontsize=9)
    cb = fig.colorbar(im, ax=ax, pad=0.01)
    cb.set_label("cold-side pressure drop (kPa)", color=INK, fontsize=9)
    cb.ax.tick_params(labelsize=8, colors=INK2)
    fig.legend([Line2D([], [], color=ORANGE, lw=1.8, ls="--"), Line2D([], [], color=INK, lw=1.4),
                Patch(facecolor="#c9daf0", edgecolor=INK2, lw=0.5)],
               ["miscella reaches 70 °C (feasible to the right)",
                "cold-side dP = 100 kPa (feasible to the right)",
                "faded: fails a limit; full colour: meets both"],
               loc="lower center", ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.45, -0.08))
    fig.suptitle("Design map: which combinations of plate count and plate gap meet both limits",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------- 6. variable properties

def fig_variable_properties(path):
    """What changes when properties depend on temperature."""
    import properties
    from phe_variable import rate_variable, film_h
    d = Design(n_plates=51, passes_h=3, passes_c=3)      # smallest feasible, variable props
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))

    T = np.linspace(10, 90, 161)
    m, w = properties.miscella(T), properties.water(T)
    ax[0].plot(T, m["mu"] * 1e3, color=BLUE, lw=2, label="miscella")
    ax[0].plot(T, w["mu"] * 1e3, color=RED, lw=2, label="hot water")
    ax[0].axhline(COLD.mu * 1e3, color=BLUE, lw=1, ls="--")
    ax[0].axhline(HOT.mu * 1e3, color=RED, lw=1, ls="--")
    ax[0].text(88, COLD.mu * 1e3, "capstone constant", color=INK2, fontsize=7.5, ha="right", va="bottom")
    ax[0].text(88, HOT.mu * 1e3, "capstone constant", color=INK2, fontsize=7.5, ha="right", va="bottom")
    ax[0].axvspan(10, 70, color=BLUE_TINT, alpha=0.5, lw=0)
    ax[0].text(40, 1.2, "miscella range", ha="center", fontsize=7.5, color=BLUE)
    ax[0].axvspan(26, 90, ymin=0.92, ymax=1, color=RED_TINT, lw=0)
    ax[0].text(58, 1.33, "hot-water range", ha="center", fontsize=7.5, color=RED)
    ax[0].set(xlabel="temperature (°C)", ylabel="viscosity (mPa s)", ylim=(0, 1.4))
    ax[0].set_title("Viscosity falls with temperature", color=INK, fontsize=10, loc="left")
    ax[0].legend(frameon=False, fontsize=8, loc="upper right", bbox_to_anchor=(1, 0.88))
    style(ax[0])

    rc, rv = rate_distributed(d, M=40), rate_variable(d, M=40)
    kind, pass_of, direction, members = pass_members(d)
    # film coefficient along the miscella path, pass by pass (variable) vs constant
    s_path, h_path = [], []
    for p in range(d.passes_c):
        j = members[("c", p)][len(members[("c", p)]) // 2]
        hj = rv["h"][j] if direction[j] > 0 else rv["h"][j][::-1]
        xc = (rv["x"][:-1] + rv["x"][1:]) / 2
        s_path.append(p * d.L + xc); h_path.append(hj)
    ax[1].plot(np.concatenate(s_path), np.concatenate(h_path), color=BLUE, lw=2,
               label="miscella, variable properties")
    n_c = len(members[("c", 0)])
    ax[1].axhline(film_coefficient(COLD, d, n_c)[2], color=BLUE, lw=1, ls="--",
                  label="miscella, constant properties")
    for p in range(1, d.passes_c):
        ax[1].axvline(p * d.L, color=GRID, lw=0.8)
    ax[1].set(xlabel="distance travelled by the miscella (m)", ylabel="film coefficient h (W/m² K)")
    jump = np.concatenate(s_path).searchsorted(2 * d.L)
    ax[1].annotate(f"pass C3 has {len(members[('c', 2)])} channels, not {n_c}:\nslower flow, lower h",
                   (2 * d.L + 0.05, np.concatenate(h_path)[jump] ), xytext=(0.66, 0.55),
                   textcoords="axes fraction", fontsize=7.5, color=INK)
    ax[1].set_title("Miscella heat transfer improves as it warms", color=INK, fontsize=10, loc="left")
    ax[1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0, 0.95))
    style(ax[1])

    # miscella pass-average temperature along its path: constant vs variable properties
    for r, ls, lab in ((rc, "--", "constant properties"), (rv, "-", "variable properties")):
        sp, tp = [], []
        for p in range(d.passes_c):
            g = members[("c", p)]
            Tp = r["T"][g].mean(axis=0)
            if direction[g[0]] < 0:
                Tp = Tp[::-1]
            sp.append(p * d.L + r["x"]); tp.append(Tp)
        ax[2].plot(np.concatenate(sp), np.concatenate(tp), color=BLUE, lw=2, ls=ls, label=lab)
        ax[2].annotate(f"{r['T_c_out']:.1f} °C", (3 * d.L, r["T_c_out"]), xytext=(4, -7 if ls == "-" else 7),
                       textcoords="offset points", fontsize=8, color=INK, va="center")
    ax[2].axhline(T_C_TARGET, color=INK, lw=0.8, ls=":")
    ax[2].text(0.05, T_C_TARGET + 1, "70 °C target", fontsize=8, color=INK)
    for p in range(1, d.passes_c):
        ax[2].axvline(p * d.L, color=GRID, lw=0.8)
    ax[2].set(xlabel="distance travelled by the miscella (m)", ylabel="miscella temperature (°C)",
              xlim=(-0.1, 5.2))
    ax[2].set_title(f"{title(d)}: outlet about 1 °C cooler\n"
                    "(miscella cp rises with T)",
                    color=INK, fontsize=10, loc="left")
    ax[2].legend(frameon=False, fontsize=8, loc="lower right")
    style(ax[2])
    fig.suptitle("Temperature-dependent properties (7 wt% oil; partly assumed data, see properties.py)",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-map", action="store_true", help="skip the design map")
    a = ap.parse_args()
    out = Path("figures"); out.mkdir(exist_ok=True)
    fig_layout(out / "diagrams_layout.png")
    fig_temperature(out / "diagrams_temperature.png")
    fig_heat_flux(out / "diagrams_heat_flux.png")
    fig_pressure(out / "diagrams_pressure.png")
    fig_variable_properties(out / "diagrams_variable_properties.png")
    if not a.no_map:
        fig_design_map(out / "diagrams_design_map.png")
    print("Saved figures/diagrams_*.png")


if __name__ == "__main__":
    main()

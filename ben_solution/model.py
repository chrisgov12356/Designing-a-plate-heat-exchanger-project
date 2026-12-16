# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Plate heat exchanger duty model: simplest version
#
# Rates the capstone plate heat exchanger: hexane-oil miscella heated from
# 10 °C by 90 °C hot water. Given a design, the model predicts the duty and
# both outlet temperatures, and the temperature along every channel.
#
# This version uses constant properties from the capstone (Tables 9.1-9.2).
# Runs as a notebook (`model.ipynb`) or a script (`python model.py`).

# %%
from pathlib import Path

import matplotlib.pyplot as plt

from inputs import Design, HOT, COLD, T_C_TARGET
from phe import rate_lumped, rate_distributed

# %% [markdown]
# ## Rate the capstone design (13 plates, 1:1 pass)

# %%
design = Design()
Q_req = COLD.C * (T_C_TARGET - COLD.T_in)
lump = rate_lumped(design)
dist = rate_distributed(design)

print(f"Required duty (10 -> 70 C):   {Q_req/1e3:7.1f} kW")
print(f"Heat-transfer area:           {design.area:7.2f} m2")
print(f"Overall U (correlations):     {lump['U']:7.1f} W/m2K")
print(f"Duty, epsilon-NTU:            {lump['Q']/1e3:7.1f} kW")
print(f"Duty, distributed model:      {dist['Q']/1e3:7.1f} kW")
print(f"Miscella outlet:              {dist['T_c_out']:7.1f} C")
print(f"Hot water outlet:             {dist['T_h_out']:7.1f} C")
print(f"Pressure drop hot / cold:     {dist['dP_h']/1e3:.1f} / {dist['dP_c']/1e3:.1f} kPa")
print(f"Energy-balance error:         {dist['balance_error']:.1e}")

# %% [markdown]
# ## Temperature along the plate in every channel
#
# Red: hot-water channels. Blue: miscella channels. The outlying lines are
# the two end channels, which have only one heated wall.

# %%
fig, ax = plt.subplots(figsize=(6.5, 4))
for j, Tj in enumerate(dist["T"]):
    hot = dist["kind"][j] == "h"
    ax.plot(dist["x"], Tj, color="tab:red" if hot else "tab:blue", lw=1.2)
ax.plot([], [], color="tab:red", label="hot water channels")
ax.plot([], [], color="tab:blue", label="miscella channels")
ax.axhline(T_C_TARGET, color="k", ls="--", lw=0.8, label="miscella target (70 °C)")
ax.set_xlabel("position along plate, x (m)")
ax.set_ylabel("temperature (°C)")
ax.set_title(f"Capstone design: {design.n_plates} plates, 1:1 pass")
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
Path("figures").mkdir(exist_ok=True)
fig.savefig("figures/temperature_profiles.png", dpi=150)
plt.show()

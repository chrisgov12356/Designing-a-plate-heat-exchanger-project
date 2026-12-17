# Sizing a Plate Heat Exchanger for Miscella Heating in a Rice Bran Oil Plant

**Team:** Chris Governor, Christina Pothier, Benjamin Uloh
**Draft for team review, 15 December 2026 (revised after the pre-report feedback)**

## Summary

A solvent extraction plant that recovers wax and rice bran oil from rice husk (Governor 2022) must heat 8.58 kg/s of hexane–oil miscella from 10 °C to at least 70 °C, using 4.40 kg/s of 90 °C hot water recovered from its condensers. The pressure drop on each side must not exceed 100 kPa. We built a channel-by-channel model of a gasketed plate heat exchanger, verified it with twelve automated checks, and used it to rate the capstone design, explain why the capstone accepted it, search for the smallest feasible design, test the effect of temperature-dependent properties, quantify sensitivity and design margins, and find the pressure that keeps the miscella liquid.

The capstone's 13-plate, single-pass unit delivers only 744 kW, about two-thirds of the required duty, so the miscella leaves at 48 °C: at the U the correlations give, the duty needs about 27 m² of plate, three times what 13 plates provide. The smallest design that meets both limits has 3 passes and 49 plates with the capstone's constant properties, or 51 plates with temperature-dependent properties. Among the uncertain inputs, hot-water flow and temperature control the outlet temperature, and the friction factor and miscella viscosity control the pressure drop. A margin study shows that extra plates can absorb fouling and correlation error, but not a shortfall in hot-water supply. We recommend **a 3-pass unit with about 85 plates at a 3 mm gap**, which meets the target with doubled fouling and a 20 % weaker heat-transfer correlation, at a cold-side pressure drop of about 35 kPa, provided the hot-water supply is held at or above nominal. Because hexane boils at 68.7 °C at atmospheric pressure, the miscella side must also be held above about 170 kPa absolute.

## 1. Problem

The exchanger heats the miscella (hexane with about 7 % dissolved rice bran oil by mass, from the plant mass balance) before it enters the solvent-recovery section. Table 1 lists the streams and the capstone design.

**Table 1. Design basis (Governor 2022, Ch. 9).**

| Quantity | Value |
|---|---|
| Miscella flow, inlet → target | 30,878 kg/h (8.58 kg/s), 10 → 70 °C |
| Hot water flow, inlet | 15,824 kg/h (4.40 kg/s), 90 °C |
| Required duty | 1.16 MW (capstone constant cp), 1.19 MW (temperature-dependent cp, 7 wt% oil) |
| Plates (capstone design) | 13, single pass on each side |
| Plate size | 1.5 m × 0.5 m effective, 0.75 mm duplex 2205 |
| Plate gap, port diameter | 3 mm, 100 mm |
| Fouling resistances | 1/30,000 (water), 1/10,000 m² K/W (miscella) |
| Pressure-drop limit | 100 kPa per side |

The questions were:
1. Does the capstone design meet the duty?
2. What is the smallest plate count and pass arrangement that meets both the temperature target and the pressure-drop limit?
3. How sensitive is that answer to uncertain inputs, and how much margin is needed?

## 2. Model

### 2.1 Geometry and pass layout

The stack of *N* plates forms *N* − 1 channels that alternate hot water and miscella. Each stream's channels are split into *P* contiguous groups (passes) that the stream flows through in series, reversing direction in each pass. Hot passes are laid out from one end of the stack and cold passes from the other, so the hot water's first pass sits beside the miscella's last pass. The arrangement is therefore countercurrent within each channel and from pass to pass (Figure 1). When the channels do not divide evenly, passes differ by one channel.

*Figure 1. Plate stack, channels and passes (`figures/diagrams_layout.png`).*

### 2.2 Heat transfer

Film coefficients come from the correlation used in the capstone (Sinnott 2005):

Nu = 0.26 Re^0.65 Pr^0.4, with hydraulic diameter *D*e = 2*b*,

and the overall coefficient includes both films, both fouling resistances and the wall:

1/U = 1/h_hot + 1/h_cold + R_f,hot + R_f,cold + t/k_w.

The capstone hand calculation omitted the wall term.

### 2.3 Distributed model

Each channel *j* is divided into *M* cells along the plate (*M* = 40 unless stated). For cell *k*, with flow direction *s*_j = ±1:

ṁ_j c_p,j s_j (T_j,k+1 − T_j,k) = Σ_neighbours U W Δx (T̄_i − T̄_j),

where T̄ is the cell-average temperature and the sum runs over the one or two adjacent channels. The inlet node of each channel is the stream inlet temperature (first pass) or the mixed outlet of the previous pass. With constant properties the system is linear and is solved as one sparse system, following the generalised-configuration approach of Gut and Pinto (2003). A lumped ε–NTU model for ideal counterflow serves as a check.

### 2.4 Pressure drop

Following Sinnott (2005), the pressure drop on each side is channel friction plus port losses:

ΔP = Σ_passes 8 j_f (L / D_e) ρ u_p² / 2 + 1.3 (ρ u_port² / 2) P, with j_f = 0.6 Re^−0.3,

where u_p is the channel velocity in pass *p*, computed from that pass's own channel count. The capstone multiplied the port loss by the number of plates; we read Sinnott as meaning the number of passes (see Sections 4.2 and 7). The friction factor carries a multiplier (1 by default) for the sensitivity study.

### 2.5 Property data

The constant-property model uses the capstone's values (Tables 9.1–9.2) on purpose: it reproduces the calculation it is checking. The temperature-dependent model uses one basis throughout, **7 wt% rice bran oil in hexane**, with the team's own data where we have it (`properties.py`):
- **Miscella density:** a linear fit to the measured densities of Magne, Durr and Skau (1953) at 10, 25 and 40 °C, interpolated to 7 wt% (`Density Change by Temperature.ipynb`): 706 kg/m³ at 10 °C, falling 0.84 kg/m³ per K. It is extrapolated above 40 °C.
- **Rice bran oil viscosity:** an Arrhenius fit to the measurements of Fasina et al. (2006) at 26, 38 and 50 °C (`Viscosity Estimation.ipynb`).
- **Hexane viscosity:** an Andrade fit to 0.300 mPa s at 25 °C and 0.235 mPa s at 50 °C (Anton Paar).
- **From pure oil to miscella viscosity:** a log-mixing rule on mass fraction, ln μ = (1 − w) ln μ_hexane + w ln μ_oil. This step is assumed, because no measured miscella viscosity is available. It gives 0.37 mPa s at 40 °C, below the capstone's 0.51 mPa s; Section 4.5 shows the viscosity hardly affects the outlet temperature.
- **Heat capacity and conductivity:** mass-weighted from hexane (NIST WebBook) and typical vegetable-oil values (assumed for the oil). The miscella cp averages 2314 J/kg K over 10–70 °C, 2.4 % above the capstone's 2260 J/kg K.
- **Water:** standard correlations (Vogel viscosity, Thiesen density, a fit to IAPWS conductivity).

An earlier version calibrated the oil fraction to 13.7 % to match the capstone viscosity. Moving to the 7 wt% basis left the 3-pass minimum and the recommended design unchanged.

### 2.6 Variable-property solution

Properties are evaluated in every cell at the local bulk temperature, which makes the system nonlinear. It is solved by Picard iteration: freeze properties, solve the sparse system, update, repeat until the largest temperature change is below 10⁻⁶ K. This takes 5–7 iterations. Because cp is linear in temperature, evaluating it at the cell-average temperature makes each cell balance an exact enthalpy balance, and pass-to-pass mixing conserves enthalpy.

### 2.7 Phase change

Hexane boils at 68.7 °C at 1 atm, below the 70 °C target, so "no phase change" holds only if the miscella is pressurised. We compute the hexane vapour pressure from the Antoine equation with the NIST WebBook constants (Williamham, Taylor et al. 1945), log₁₀(P/bar) = 4.00266 − 1171.53/(T/K − 48.784), fitted over 13–69.5 °C and extrapolated above (Lange's constants, which extend to 92 °C, agree within 1 %). The miscella bubble pressure follows from Raoult's law with the oil non-volatile; the oil is under 1 mol % of the miscella, so it lowers the bubble pressure by under 1 %. The hottest point the miscella touches is the surface on its side of a plate, at T_s = T_bulk + q/h_cold. The pressure is lowest at the outlet, so we require the outlet pressure to exceed the bubble pressure at the hottest surface anywhere in the exchanger, which is conservative.

## 3. Verification

Table 2 lists the twelve automated checks in `test_model.py`. All pass.

**Table 2. Verification checks.**

| Check | Criterion | Result |
|---|---|---|
| Energy balance (constant properties) | hot loss = cold gain | error < 10⁻⁸ |
| Grid convergence (constant) | 10 → 160 cells changes duty | < 0.01 % |
| Agreement with ε–NTU (1 pass; 13, 41, 111 plates) | within 3 % | pass |
| Monotonicity | duty rises with plate count | pass |
| Per-pass pressure drop | unequal passes summed correctly; equal passes match closed form | pass (10⁻¹²) |
| Design-search minimality | result feasible; next smaller infeasible | pass |
| Design-search caching | each queried configuration is rated once | pass |
| Minimum search geometry | includes N = 2P + 1, one hot/cold channel per pass | pass |
| Variable model, constant inputs | reproduces constant model | difference < 10⁻⁹ |
| Variable model energy and grid | enthalpy balance; 20 → 80 cells | < 10⁻⁶; < 0.01 % |
| Variable model vs `solve_bvp` (1 pass) | within 3 % | 1.9 %, 0.7 %, 0.3 % at 13, 41, 111 plates |
| Hexane vapour pressure | 1 atm at the 68.7 °C boiling point | within 0.5 % |

The remaining differences from ε–NTU and `solve_bvp` come from the end channels, which have only one heated wall and which the ideal-counterflow solutions ignore. The difference shrinks as plates are added, as expected.

Two errors in an earlier version of the design search were found and fixed during verification. First, the search stopped at the first design that reached 70 °C, even when that design failed the pressure limit, so it never tested larger designs with lower velocities. Second, the pressure drop used the first pass's channel count for every pass. Together these had led to the wrong conclusion that 2 passes with 59 plates was the smallest feasible design. Ben found and fixed both on the `ben/design-search-sensitivity` branch, which has been merged.

## 4. Results

### 4.1 Capstone design

The 13-plate unit has U = 2300 W/m² K and 8.25 m² of area. It delivers 744 kW (ε–NTU: 758 kW), 64 % of the required duty: the miscella leaves at 48.4 °C and the hot water at 49.7 °C. The pressure drops are 11.5 kPa (hot) and 51.5 kPa (cold).

### 4.2 Why the capstone accepted 13 plates

Table 3 puts the capstone hand calculation and the model on the same footing, using the capstone's properties and correlations and pure counterflow (`capstone_check.py`).

**Table 3. Capstone reconciliation.**

| Quantity | Value |
|---|---|
| Required duty; hot-water outlet at that duty | 1163 kW; 27.0 °C |
| Log-mean temperature difference | 18.5 K |
| UA needed | 63.0 kW/K |
| U from the correlations (h_hot 11,700, h_cold 5,680 W/m² K) | 2300 W/m² K |
| Area needed at that U | 27.4 m² (about 39 plates) |
| Area of 13 plates: 11 transferring heat / all 13 | 8.25 / 9.75 m² |
| U that 13 plates would need | 7640 / 6460 W/m² K |
| U without the wall resistance | 2530 W/m² K |
| Cold-side ΔP, port loss per pass / per plate | 51.5 / 65.6 kPa |

At the U its own correlations give, the duty needs about 27 m², which appears to match the capstone's own first area estimate (to confirm in Chapter 9). The final 13-plate design would need a U about three times higher. The two differences we found in the hand calculation do not explain this. Leaving out the wall resistance raises U by only 10 %, and counting the port loss per plate instead of per pass changes the pressure drop, not the duty. The area convention (11 or 13 plates) changes the required U by only 15 %. The plate count was reduced to raise the velocity, but the duty was not re-checked against the smaller area. _[Chris: confirm against Chapter 9 which U the final design assumed.]_

### 4.3 Design search

For each pass arrangement, the search finds the fewest plates (odd counts, at least one channel per pass) that reach 70 °C and keep both pressure drops within 100 kPa. Duty rises and pressure drop falls with plate count, so the feasible designs form a single range above a threshold.

**Table 4. Smallest feasible designs (3 mm gap).**

| Passes | Constant properties | Variable properties | ΔP hot / cold, variable (kPa) |
|---|---|---|---|
| 1 | 111 | 129 | 0.4 / 1.9 |
| 2 | 59 | 67 | 4.3 / 18.3 |
| 3 | 49 | **51** | 19.6 / 80.5 |

More passes mean fewer channels share each stream's flow, so the velocity and the film coefficients rise. That reduces the plate count, but the pressure drop rises steeply, because friction grows with roughly the 1.7 power of velocity and the path is longer (Figure 2). With constant properties, 3 passes and 45 plates reaches 70 °C but exceeds the pressure limit (112 kPa); 49 plates is the first feasible count. Figure 3 maps feasibility over plate count and plate gap: the smallest 3-pass design sits where the 70 °C and 100 kPa boundaries meet.

*Figure 2. Pressure-drop breakdown and pressure along the miscella path (`figures/diagrams_pressure.png`).*
*Figure 3. Design map over plate count and plate gap (`figures/diagrams_design_map.png`).*

### 4.4 Inside the exchanger

Figures 4 and 5 show the temperature and heat-flux fields of the 3-pass, 49-plate design. Most plates carry about 25 kW. At the two pass boundaries, however, a miscella channel in its last, warmest pass sits beside a hot-water channel in a later, already-cooled pass. Over part of those plates the heat flows backwards, from miscella to water, at up to 20 kW/m², and each of those plates carries only about 3 kW. Multi-pass layouts therefore lose roughly two plates' worth of heat transfer to this effect, in addition to their higher pressure drop.

*Figure 4. Temperature in every channel, and each stream along its path (`figures/diagrams_temperature.png`).*
*Figure 5. Heat flux through every plate, with a close-up of eight channels (`figures/diagrams_heat_flux.png`).*

### 4.5 Effect of temperature-dependent properties

With temperature-dependent properties, the duty changes by less than 1 % (Figure 6). Two effects roughly cancel: the miscella's film coefficient improves by about 10 % as it warms, and the hot water is less viscous than the capstone assumed. The miscella outlet, however, is about 1 °C cooler. Its heat capacity rises with temperature, and its average over 10–70 °C is about 2.4 % above the capstone's constant value, so the same heat warms it less. Both constant-property candidates then just miss the target (49 plates: 69.8 °C; 59 plates: 69.2 °C), and the smallest feasible designs grow to 51 and 67 plates. This conclusion rests on the oil heat capacity, which is a typical value rather than a measurement (Section 7).

*Figure 6. Property curves, miscella film coefficient along its path, and outlet temperature with constant and variable properties (`figures/diagrams_variable_properties.png`).*

### 4.6 Sensitivity analysis

Only uncertain inputs were varied. Plate count, passes and plate gap are design choices, so they were held fixed for each design and explored with the design search and the design map (Figure 3) instead. (A first version also varied the plate gap, which then accounted for 99 % of the pressure-drop variance almost by construction.) Table 5 lists the inputs, their ranges and the basis for each range. Most ranges are assumed exploration ranges, not measured uncertainties.

**Table 5. Uncertain inputs (uniform over each range).**

| Input | Range | Basis |
|---|---|---|
| Hot-water inlet temperature | 85–95 °C | assumed plant operating swing (proposal, section 5) |
| Hot-water flow | ±15 % | assumed plant operating swing (proposal, section 5) |
| Nusselt multiplier | 0.8–1.2 | assumed correlation error; the correlation ignores the chevron angle |
| Reynolds exponent | 0.60–0.70, anchored at Re = 4000 | assumed; changes the slope, not the level |
| Fouling, each side | 0 to 2× nominal | clean to twice the Sinnott (2005) value used in the capstone |
| Friction multiplier | 0.8–1.2 | assumed friction-correlation error |
| Miscella viscosity | ±30 % | assumed; no measured miscella viscosity (the 7 wt% mixing-rule value is 28 % below nominal) |

Three methods were applied to the outlet temperature and the cold-side pressure drop of the 3-pass, 49-plate and 2-pass, 59-plate minimum designs and the recommended 3-pass, 85-plate design, using constant properties and SALib (Herman and Usher 2017):
- one-at-a-time swings;
- Morris screening (Morris 1991; Campolongo et al. 2007), with 50 trajectories;
- Sobol indices (Saltelli et al. 2010), with N = 1024, 10,240 runs per design.

**Table 6. Total-order Sobol indices.**

| Input | Outlet temperature (49 / 59 / 85 plates) | Cold-side ΔP (all designs) |
|---|---|---|
| Hot-water flow | 0.44 / 0.44 / 0.53 | 0.00 |
| Hot-water inlet temperature | 0.35 / 0.35 / 0.37 | 0.00 |
| Fouling, cold side | 0.14 / 0.10 / 0.05 | 0.00 |
| Nu multiplier | 0.06 / 0.09 / 0.05 | 0.00 |
| Fouling, hot side | 0.02 / 0.01 / 0.01 | 0.00 |
| Miscella viscosity | 0.00 / 0.01 / 0.00 | 0.17 |
| Re exponent | 0.00 / 0.00 / 0.00 | 0.00 |
| Friction multiplier | 0.00 / 0.00 / 0.00 | 0.83 |

The findings:
- **The hot-water supply controls the outlet temperature.** Hot-water flow and inlet temperature together account for about 80 % of its variance, and each moves the outlet by about ±4 °C across its range.
- **Correlation error controls the pressure drop.** At the top of their ranges, the friction factor and the viscosity take the 49-plate design to 115 and 104 kPa, over the limit. The 85-plate design stays below 47 kPa.
- **The inputs act almost independently.** First-order and total indices agree, and Morris σ is small relative to μ*.
- **The Reynolds exponent, hot-side fouling and viscosity are negligible** for the outlet temperature.
- **Only the recommended design is robust to the exchanger-side inputs.** 35 % (49 plates), 48 % (59 plates) and 86 % (85 plates) of the sampled range meet both limits. Every failure of the 85-plate design is a cold outlet caused by low hot-water flow or temperature.

### 4.7 Margin study

To size a margin, each unfavourable condition was applied on its own, using the variable-property model. Before any search, the hot water's maximum possible duty (cooling to the 10 °C miscella inlet) is compared with the required duty.

**Table 7. Fewest plates under each scenario (variable properties).**

| Scenario | 3 passes | 2 passes | 1 pass |
|---|---|---|---|
| Nominal | 51 | 67 | 129 |
| Fouling 2× | 71 | 89 | 155 |
| Nu correlation −20 % | 65 | 91 | 201 |
| Fouling 2× and Nu −20 % | 85 | 115 | 231 |
| Hot water at 85 °C | 93 | 133 | > 241 |
| Hot-water flow −15 % | 169 | > 241 | > 241 |
| All four together | impossible | impossible | impossible |

Exchanger-side uncertainty (fouling and correlation error) is covered by about 34 extra plates on a 3-pass unit. Hot-water shortfalls are far more costly. With 15 % less hot water, the hot outlet must approach the miscella inlet temperature, so the temperature driving force collapses and the plate count more than triples. With all four conditions together, even an infinitely large exchanger fails: the hot water can supply at most 1171 kW against 1191 kW required.

### 4.8 Pressure needed to keep the miscella liquid

**Table 8. Boiling check (variable properties, `boiling_check.py`).**

| Design | Plates | Miscella out (°C) | Hottest surface (°C) | Minimum outlet pressure (kPa abs) | Minimum inlet pressure (kPa abs) |
|---|---|---|---|---|---|
| Smallest, 3 passes, 51 plates | fouled / clean | 70.1 / 73.2 | 80.3 / 84.7 | 142 / 162 | 223 / 242 |
| Recommended, 3 passes, 85 plates | fouled / clean | 73.4 / 75.4 | 82.7 / 85.7 | 153 / 166 | 188 / 201 |

Clean plates give the highest surface temperatures, because U is higher. For the recommended design, the miscella outlet must be held at or above about **170 kPa absolute (about 0.7 bar gauge)**, and the pump must deliver at least about 200 kPa absolute at the inlet. At atmospheric pressure the miscella would boil inside the exchanger. The flash tank downstream needs a let-down valve after the exchanger.

## 5. Discussion

The capstone design is undersized because 13 plates give too little area: at the U the correlations give, the duty needs about 27 m², and the 13-plate design would need about three times that U. The model also shows two corrections to the capstone hand calculation (the wall resistance and the port-loss factor). Neither changes that conclusion.

The design question is a trade-off between plate count and pressure drop, set by the number of passes. The 3-pass layout is the most compact in every scenario, and the 100 kPa limit is what stops the search from moving to 4 or more passes. The 3-pass minimum design is a poor final choice, though: it sits on both constraint boundaries at once (Figure 3), so any small adverse change in fouling, the correlations or the hot-water supply violates a limit.

The sensitivity and margin studies point the same way. The exchanger itself can be made robust to its own uncertainties (fouling and the heat-transfer and friction correlations) at modest cost. The pressure drop then falls well below the limit, because extra plates also lower the velocity. The hot-water supply is different: its flow and temperature appear in the energy balance itself, and close to the limit no exchanger can compensate. The plant should treat a minimum hot-water flow and temperature as an operating requirement, and the same holds for the miscella-side pressure that keeps the hexane liquid.

## 6. Conclusions and recommendation

1. The capstone's 13-plate unit delivers 744 kW, 64 % of the required duty. At the U its correlations give, the duty needs about 27 m², three times the area of 13 plates.
2. The smallest design meeting both limits is 3 passes with 49 plates (constant properties) or 51 plates (temperature-dependent properties), but it has no margin.
3. Temperature-dependent properties change the duty by less than 1 % but lower the outlet by about 1 °C, through the miscella heat capacity.
4. Among the uncertain inputs, hot-water flow and temperature control the outlet temperature, and the friction factor and viscosity control the pressure drop.
5. **Recommendation: 3 passes, about 85 plates, 3 mm gap.** At nominal conditions it heats the miscella to 73.4 °C (1262 kW). With doubled fouling and a 20 % weaker correlation it still reaches 70.1 °C. Its pressure drops are about 8.5 kPa (hot) and 35 kPa (cold), and 86 % of the uncertainty range meets both limits. Hot-water supply must be held at or above 90 °C and 4.4 kg/s, and the miscella outlet above about 170 kPa absolute so that the hexane does not boil.

## 7. Limitations and further work

- **Property data.** The miscella density and the oil viscosity come from measurements, but the miscella viscosity uses an assumed mixing rule, the oil heat capacity and conductivity are typical values, and the density fit is extrapolated above 40 °C. The heat-capacity result in Section 4.5 depends directly on them. Measured miscella viscosity and heat capacity at 7 wt% would be the most useful improvement.
- **Correlation.** The capstone correlation ignores the plate chevron angle, which the capstone did not specify. A chevron-angle correlation (e.g. Kumar 1984; Martin 1996) should be compared.
- **Port losses.** These are multiplied by the number of passes; the capstone used the number of plates. This needs confirming against Sinnott.
- **Boiling.** The bubble pressure uses pure-hexane vapour pressure; commercial hexane is a mixture of isomers and boils over a range, so its pressure should be checked against the supplier's data.
- **Other assumptions.** The sensitivity ranges are exploration ranges, and the sensitivity study used constant properties. Only equal pass numbers on both sides are verified. Time-dependent fouling (cleaning interval), flow maldistribution and the wall-temperature viscosity correction are not modelled.

## References

- Campolongo, F., Cariboni, J., Saltelli, A. (2007). An effective screening design for sensitivity analysis of large models. *Environmental Modelling & Software* 22, 1509–1518.
- Fasina, O. O., Hallman, H., Craig-Schmidt, M., Clements, C. (2006). Predicting temperature-dependence viscosity of vegetable oils from fatty acid composition. *Journal of the American Oil Chemists' Society* 83. https://doi.org/10.1007/s11746-006-5044-8
- Governor, C. (2022). *Design of Plate Heat Exchanger*, Chapter 9 of the capstone design report (wax and rice bran oil from rice husk). KNUST.
- Gut, J. A. W., Pinto, J. M. (2003). Modeling of plate heat exchangers with generalized configurations. *International Journal of Heat and Mass Transfer* 46, 2571–2585. https://doi.org/10.1016/S0017-9310(03)00040-1
- Herman, J., Usher, W. (2017). SALib: An open-source Python library for sensitivity analysis. *Journal of Open Source Software* 2(9), 97. https://doi.org/10.21105/joss.00097
- Magne, F. C., Durr, R. L., Skau, E. L. (1953). Density-composition-temperature data for rice bran oil–commercial hexane miscellas. *Journal of the American Oil Chemists' Society* 30, 8–9. https://doi.org/10.1007/BF02639910
- Morris, M. D. (1991). Factorial sampling plans for preliminary computational experiments. *Technometrics* 33, 161–174.
- Saltelli, A., Annoni, P., Azzini, I., Campolongo, F., Ratto, M., Tarantola, S. (2010). Variance based sensitivity analysis of model output. *Computer Physics Communications* 181, 259–270.
- NIST Chemistry WebBook, n-hexane: Antoine equation parameters (from Williamham, Taylor et al. 1945) and liquid heat capacity. https://webbook.nist.gov/cgi/cbook.cgi?ID=C110543
- Sinnott, R. K. (2005). *Coulson and Richardson's Chemical Engineering, Volume 6: Chemical Engineering Design*, 4th ed. Elsevier.
- Anton Paar. Viscosity of hexane (table of dynamic viscosity against temperature). https://wiki.anton-paar.com/en/hexane/

## Contributions and use of AI


- **Ben:** design search, verification and sensitivity analysis, as allocated in the proposal. With Codex assistance, I contributed the earlier fixes that continue searching after pressure-limit failures and sum each pass's own hydraulic losses. In the 17 December review I corrected unnecessary repeated model evaluations in the search cache and the skipped one-channel-per-pass lower bound, added two regression checks, and reran the twelve-check suite. I also added the missing SALib and pandas dependency declarations and contributed the design-search method, comparison of nominal and margin designs, and sensitivity limitations to the shared Overleaf report. The code, numerical execution and prose used AI assistance; these checks establish numerical consistency rather than experimental validation.
- **Chris:** I set the project's question and concept: re-rating the plate heat exchanger from my capstone plant design and asking whether its 13-plate design would actually reach 70 °C within the pressure-drop limit. I supplied the design basis from my capstone report (stream data, plate geometry, correlations and fouling factors), chose the channel-by-channel modelling approach, and decided which questions the model should answer: rating the capstone unit, finding the smallest feasible design, and testing its margins. I used Claude (Anthropic) to write the first version of the model code (inputs.py, phe.py, model.py, design_search.py, test_model.py) from those inputs, and later to add the boiling check and the capstone reconciliation and to restructure the repository after the pre-report feedback. I debugged the model by running it locally, comparing its results with my capstone hand calculation, and following up where they disagreed. I also maintained the repository and presented the model and its findings in class.
- **Cristina:** _[to complete]_

**Use of AI.** We used Claude (Anthropic) and Codex (OpenAI). Claude wrote most of the code from the design basis in Chris's capstone report, including the model, design search, sensitivity analysis, property model and summary notebook. It also helped draft the README and this report. Codex and Claude found and fixed two errors in the design search. The project question, design basis, property data and modelling decisions were ours. We checked the AI's work with twelve automated tests against analytical solutions, by comparing results with the capstone hand calculation, and by checking property data against the cited sources

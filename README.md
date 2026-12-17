# Plate Heat Exchanger Model: Heat Recovery in Solvent Oil Extraction

**Team:** Chris Governor, Christina Pothier, Benjamin Uloh

A rating model for the gasketed plate heat exchanger in Chris's capstone plant design (wax and rice bran oil from rice husk, KNUST 2022, Ch. 9). The exchanger heats hexane–oil miscella from 10 °C to a 70 °C target using 90 °C hot water recovered from the plant's condensers, with at most 100 kPa pressure drop on each side.

Given a design (plate count, passes, geometry) and the inlet streams, the model predicts the duty, both outlet temperatures, both pressure drops and the temperature along every channel. It does not assume outlet temperatures or an overall heat-transfer coefficient. It runs with constant properties (the capstone's values) or with temperature-dependent properties.

**Start here:** open `Frontend.ipynb`. It runs the whole project in order and explains each result.

## How to run

**Environment:** Python 3.10 or newer. Tested with Python 3.12–3.13, NumPy 2.5, SciPy 1.18, Matplotlib 3.11, SALib 1.6 and pandas 3.0.

```bash
git clone https://github.com/chrisgov12356/Designing-a-plate-heat-exchanger-project.git
cd Designing-a-plate-heat-exchanger-project
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Then either:

```bash
jupyter lab Frontend.ipynb         # summary notebook: Kernel > Restart Kernel and Run All Cells (about 1 min)
python make_figures.py             # regenerate every figure and table in figures/ and results/ (about 8 min on 8 cores)
```

or run the steps one at a time:

```bash
python test_model.py               # 12 verification checks (also works with pytest)
python model.py                    # rate the capstone design; figures/temperature_profiles.png
python capstone_check.py           # why the capstone accepted 13 plates; results/capstone_check.csv
python design_search.py            # smallest designs (constant properties); figures/duty_vs_plates.png
python design_search.py --scenarios  # also the margin study (about 2.5 min); results/scenarios.csv
python phe_variable.py             # constant vs variable properties for the key designs
python properties.py               # property tables used by the variable-property model
python boiling_check.py            # pressure needed to keep the miscella liquid; results/boiling.csv
python diagrams.py                 # explanatory diagrams (about 30 s); figures/diagrams_*.png
python sensitivity.py              # local, Morris and Sobol sensitivity (about 3 min on 8 cores; --quick for a smoke test)
```

`Frontend.ipynb` loads the saved sensitivity and scenario results from `results/`; set `RUN_SENSITIVITY = True` or `RUN_SCENARIOS = True` in its first code cell to recompute them. `model.ipynb` is paired with `model.py` through Jupytext (`jupytext --sync model.ipynb`). Both notebooks use the standard Python 3 kernel.

## Files

| File | Contents | Owner |
|---|---|---|
| `Frontend.ipynb` | Summary notebook: every result in order, with explanations and diagrams | Ben |
| `inputs.py` | Capstone stream properties, plate geometry and design limits | Christina |
| `Viscosity Estimation.ipynb` | Arrhenius fit to measured rice bran oil viscosities (Fasina et al. 2006) | Christina |
| `Density Change by Temperature.ipynb` | Density of 7 wt% miscella from measured data (Magne et al. 1953) | Christina |
| `properties.py` | Temperature-dependent properties of water and 7 wt% miscella; hexane vapour pressure | Ben, data from Christina |
| `phe.py` | Correlations, channel layout, ε–NTU and distributed rating models | Chris |
| `phe_variable.py` | Distributed model with temperature-dependent properties; `solve_bvp` cross-check | Ben |
| `model.py` / `model.ipynb` | Rates the capstone design and plots the channel temperatures | Chris |
| `capstone_check.py` | Reconciles the model with the capstone hand calculation | Chris |
| `design_search.py` | Fewest plates per pass arrangement meeting both limits; margin scenarios | Ben |
| `boiling_check.py` | Hottest miscella-side surface and the pressure that keeps the miscella liquid | Chris |
| `sensitivity.py` | Local, Morris and Sobol sensitivity to the uncertain inputs | Ben |
| `diagrams.py` | Plate stack, temperature and heat-flux maps, pressure drop, design map, property effects | Ben |
| `test_model.py` | Verification checks | Ben |
| `make_figures.py` | Runs every step above and regenerates all figures and tables | Chris |
| `figures/`, `results/` | Saved figures and tables from the full runs | |

Ben's design-search branch (`ben/design-search-sensitivity`) has been merged; its fixes now live in `phe.py` and `design_search.py`.

**Verification checks** (`test_model.py`, all passing): energy balance closes; grid convergence; agreement with the ε–NTU counterflow solution (single pass, within 3 %); duty rises with plate count; pressure drop uses each pass's own channel count; the design search returns the smallest feasible design and keeps searching past pressure failures; the variable-property model reduces exactly to the constant-property one; the variable-property enthalpy balance closes and is grid-converged; the variable-property model agrees with an independent `solve_bvp` counterflow solution (1.9 % at 13 plates, 0.3 % at 111); the hexane Antoine equation reproduces the normal boiling point; repeated design queries reuse their solver result; and the search includes the one-channel-per-pass lower bound.

## Model assumptions

- Steady state; the exchanger is well insulated (no heat loss to the surroundings).
- Equal flow in every channel of a pass; streams mix fully between passes.
- Film coefficients from Nu = 0.26 Re^0.65 Pr^0.4 and friction from j_f = 0.6 Re^−0.3 (Sinnott 2005, as in the capstone). U includes both films, both fouling resistances and the plate wall.
- **No phase change, provided the miscella side is pressurised.** Hexane boils at 68.7 °C at 1 atm, below the 70 °C target. `boiling_check.py` gives the pressure needed (see results).
- Equal numbers of passes on both sides (other layouts run but are not verified).

## Property data: one basis

- **Constant-property model** (`inputs.py`): the capstone's values (Tables 9.1–9.2), e.g. miscella density 660 kg/m³ and viscosity 0.51 mPa s. These are kept on purpose, because this model reproduces the capstone calculation it is checking.
- **Temperature-dependent model** (`properties.py`): miscella of **7 wt% rice bran oil in hexane**, the plant mass-balance figure, using the team's data:
  - density from Christina's fit to the measured data of Magne, Durr & Skau (1953), interpolated to 7 wt% (706 kg/m³ at 10 °C; extrapolated above 40 °C);
  - rice bran oil viscosity from Christina's Arrhenius fit to Fasina et al. (2006);
  - **pure oil → miscella viscosity:** log-mixing rule on mass fraction, ln μ = (1 − w) ln μ_hexane + w ln μ_oil. This step is **assumed**: no measured miscella viscosity is available. It gives 0.37 mPa s at 40 °C;
  - hexane viscosity, heat capacity and conductivity from the Anton Paar table and the NIST WebBook; oil heat capacity and conductivity are typical vegetable-oil values (assumed);
  - hexane vapour pressure from the NIST WebBook Antoine constants (Williamham, Taylor et al. 1945).

An earlier version calibrated the oil fraction to 13.7 % to match the capstone's viscosity. Switching to 7 wt% left the 3-pass minimum (51 plates) and the recommendation (85 plates) unchanged.

## Current results

**Capstone design.** The 13-plate, 1:1-pass unit delivers 744 kW, 64 % of the required 1163 kW, so the miscella leaves at 48 °C instead of 70 °C.

**Why the capstone accepted it** (`capstone_check.py`). The duty needs UA ≈ 63 kW/K. At the U the correlations give (about 2300 W/m² K), that is about 27 m², or roughly 39 plates; 13 plates have 8.25 m². To work, 13 plates would need U ≈ 6500–7600 W/m² K. Neither difference we found in the hand calculation explains this: the omitted wall resistance changes U by 10 %, and counting the port loss per plate instead of per pass adds 14 kPa to the pressure drop.

**Smallest designs meeting both limits** (70 °C outlet, ΔP ≤ 100 kPa per side, 3 mm gap):

| Passes | Constant properties | Temperature-dependent | ΔP cold, temperature-dependent (kPa) |
|---|---|---|---|
| 1 | 111 plates | 129 plates | 1.9 |
| 2 | 59 plates | 67 plates | 18.3 |
| 3 | 49 plates | **51 plates** | 80.5 |

With constant properties, 3 passes and 45 plates reaches 70 °C but exceeds the pressure limit (112 kPa). With temperature-dependent properties the duty changes by under 1 %, but the outlet is about 1 °C cooler, because the miscella heat capacity rises with temperature.

**Margin study** (temperature-dependent properties, fewest plates for 3 passes; 2 passes in brackets):

| Scenario | 3 passes (2 passes) |
|---|---|
| Nominal | 51 (67) |
| Fouling 2× | 71 (89) |
| Nu correlation −20 % | 65 (91) |
| Fouling 2× and Nu −20 % | **85** (115) |
| Hot water at 85 °C | 93 (133) |
| Hot-water flow −15 % | 169 (none up to 241) |
| 85 °C, −15 % flow, fouling 2×, Nu −20 % | impossible: the hot water can supply at most 1171 kW, against 1191 kW needed |

**Sensitivity** (constant properties; only uncertain inputs are varied, with the ranges and their basis in `results/sensitivity_ranges.csv`). Plate gap is a design choice, so it is covered by the design search and the design map instead. The outlet temperature depends mainly on hot-water flow (Sobol ST 0.44–0.53) and hot-water inlet temperature (0.35–0.37), then cold-side fouling and the Nu multiplier. The cold-side pressure drop depends on the friction factor (0.83) and the miscella viscosity (0.17). Inputs act almost independently. The share of the input ranges meeting both limits is 35 % for the 49-plate design, 48 % for the 59-plate design and 86 % for the recommended 85-plate design, whose remaining failures are all hot-water shortfalls.

**Boiling** (`boiling_check.py`). The hottest miscella-side surface of the recommended design reaches about 86 °C when the plates are clean. The miscella outlet must therefore be held at **at least about 170 kPa absolute**, and the inlet at about 200 kPa absolute. At atmospheric pressure the miscella would boil inside the exchanger.

**Recommendation.** A 3-pass unit with about 85 plates (3 mm gap). It heats the miscella to 73.4 °C at nominal conditions, and still reaches 70.1 °C with doubled fouling and a 20 % weaker heat-transfer correlation, at a cold-side ΔP of about 35 kPa. Two operating requirements come with it: hold the hot-water supply at or above nominal (90 °C, 4.4 kg/s), because shortfalls there cannot be covered by more plates; and keep the miscella side above about 170 kPa absolute.

## Limitations and open questions

1. **Property data.** The miscella viscosity comes from an assumed mixing rule, oil heat capacity and conductivity are typical values, and the density fit is extrapolated above 40 °C. The outlet temperature depends on the miscella heat capacity, so measured data at 7 wt% would be the most useful improvement.
2. **Sensitivity ranges are exploration ranges,** not measured uncertainties, and the sensitivity study uses constant properties.
3. **Correlation choice.** The capstone correlations ignore the chevron angle, which the capstone did not specify. A chevron-angle correlation (Kumar 1984; Martin 1996) would be better.
4. **Port pressure loss** is multiplied by the number of passes; the capstone multiplied it by the number of plates. We read Sinnott as meaning passes.
5. **Capstone reconciliation.** The check shows the 13-plate design needed about three times the U the correlations give, but the exact step in the hand calculation where that U came from still has to be traced in Chapter 9.
6. **Not modelled:** fouling that grows with time (cleaning interval), flow maldistribution between channels, and the wall-temperature viscosity correction.

## References

- Fasina, O. O., Hallman, H., Craig-Schmidt, M., Clements, C. (2006). Predicting temperature-dependence viscosity of vegetable oils from fatty acid composition. *JAOCS* 83. https://doi.org/10.1007/s11746-006-5044-8
- Governor, C. (2022). *Design of Plate Heat Exchanger*, Chapter 9 of the capstone design report. KNUST.
- Gut, J. A. W., Pinto, J. M. (2003). Modeling of plate heat exchangers with generalized configurations. *Int. J. Heat Mass Transfer* 46, 2571–2585. https://doi.org/10.1016/S0017-9310(03)00040-1
- Herman, J., Usher, W. (2017). SALib: An open-source Python library for sensitivity analysis. *JOSS* 2(9), 97. https://doi.org/10.21105/joss.00097
- Magne, F. C., Durr, R. L., Skau, E. L. (1953). Density-composition-temperature data for rice bran oil–commercial hexane miscellas. *JAOCS* 30, 8–9. https://doi.org/10.1007/BF02639910
- NIST Chemistry WebBook, n-hexane (Antoine parameters and liquid heat capacity). https://webbook.nist.gov/cgi/cbook.cgi?ID=C110543
- Sinnott, R. K. (2005). *Coulson and Richardson's Chemical Engineering, Vol. 6: Chemical Engineering Design*, 4th ed. Elsevier.

## Use of AI

### Tools

- **Claude (Anthropic)**, through claude.ai, in Chris's and Ben's conversations.
- **Codex (OpenAI)**, in Ben's work on the `ben/design-search-sensitivity` branch.

### What they were used for

- **First version of the model.** Claude wrote `inputs.py`, `phe.py`, `model.py`, `design_search.py` and `test_model.py` from the properties and parameters in Chris's capstone report.
- **Bug fixes.** Codex, and then Claude, found and fixed the early stop in the design search and the first-pass channel count in the pressure drop.
- **Later code.** Claude wrote `properties.py`, `phe_variable.py`, `sensitivity.py`, `diagrams.py`, the margin study, `capstone_check.py`, `boiling_check.py`, `make_figures.py`, the extra verification tests and `Frontend.ipynb`.
- **Revisions after the pre-report feedback.** Claude merged Ben's branch, moved the property model onto Christina's 7 wt% data, removed plate gap from the sensitivity study, added the boiling check and the capstone reconciliation, and reran everything.
- **Writing.** Claude helped draft the proposal, the work allocation, this README and the report.

### How we checked the AI's work

- **Automated checks.** The 12 tests in `test_model.py` compare the model with analytical solutions (ε–NTU, `solve_bvp`) and check conservation, grid convergence and the search logic.
- **Capstone numbers.** The model reproduces the capstone's stream data (Tables 9.1–9.2), and `capstone_check.py` compares it with the hand calculation.
- **Property data.** Values were checked against the cited sources: NIST, Anton Paar, Fasina et al. and Magne et al.
- **Our own checks.** _[Each team member: in your own words, what you checked by hand, changed or decided, and what you can explain in class.]_

### Ben's contribution update on 17 December 2026

With Codex assistance, I reviewed the latest shared code and reran the verification suite. I corrected the design-search cache: `dict.setdefault(n, rated(n))` evaluates the solver even when the result is already stored, so the thermal and combined-constraint searches now reuse a single rating per configuration. I also corrected the first admissible odd plate count to `2 * passes + 1`, which gives one channel per pass on each stream; the previous `4 * passes + 1` could skip valid small designs. Two new regression checks cover both cases, bringing the suite to 12 passing checks.

I added SALib 1.6.0 and pandas to `requirements.txt`, because the sensitivity scripts and summary notebook depend on them. The nominal constant-property minima remain 111, 59 and 49 plates for one, two and three passes. The current variable-property results and scenario assumptions are reported separately, rather than treating the constant-property and variable-property numbers as interchangeable.

I contributed the search method, nominal-design comparison, operating-margin discussion and sensitivity interpretation to the shared [Overleaf report](https://www.overleaf.com/project/6b05b1350b7d7cd627ef9323), and checked its compiled figures. Codex assisted with the code edits, test execution and report prose. These numerical checks are not experimental validation; the parameter ranges and final interpretations still require team review.

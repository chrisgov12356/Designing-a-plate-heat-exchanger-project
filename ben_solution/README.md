# Ben's plate heat exchanger work

## Assignment and result

Teamallocation.docx assigns Ben repository setup, a command-line runner, design search, local checks, Morris screening, Sobol indices, and figures. The report section is due December 10, 2026. This package supplies those components for the available constant-property model. It does not claim completion of the team's planned variable-property study.

The smallest feasible design in the odd-plate, equal-pass family is **49 plates and 3 passes on each side**. At 160 cells per channel it gives 1180.28 kW, a cold outlet of 70.8881 C, a hot outlet of 26.0674 C, and hot/cold pressure drops of 21.4385/96.1274 kPa. This is a nominal model result with only 3.8726 kPa cold-side pressure margin; it is not a validated equipment specification.

| Equal passes | First feasible plate count | Duty kW | Cold outlet C | Hot pressure kPa | Cold pressure kPa |
|---|---:|---:|---:|---:|---:|
| 1 | 111 | 1163.68 | 70.0322 | 0.469 | 2.339 |
| 2 | 59 | 1164.85 | 70.0925 | 5.478 | 24.873 |
| 3 | 49 | 1180.28 | 70.8881 | 21.438 | 96.127 |

The required duty is computed from the cold stream, not imposed as an outlet boundary condition. The 59-plate two-pass design remains a useful comparison with substantially more hydraulic margin. Sensitivity analysis is explicitly performed at this fixed 59-plate design, allowing comparison with the original README; it does not establish robustness of the 49-plate alternative.

## Run

Use Python 3.12 or newer in a virtual environment:

```
python -m venv .venv
.venv\Scripts\activate
python -m pip install -r requirements.txt
python run.py
python check_minimum.py
```

On macOS/Linux activate with `source .venv/bin/activate`.
`python test_model.py` runs the seven checks independently. `run.py` saves tables in results/ and figures in figures/. The sensitivity run performs 352 Morris evaluations and 3072 + 6144 Sobol evaluations, plus local and grid checks. Seeds are fixed to 2026. Raw sample arrays are retained. Sobol uses first-order and total indices with 1000 bootstrap resamples and 95% confidence intervals. Compare N=256 and N=512 in results/sobol.csv; these are preliminary sampling levels, not a blanket convergence claim. No second-order pair indices are estimated. Small negative estimated indices are retained rather than silently clipped.

## Corrections and verification

The original search stopped at the first thermally sufficient design, even if its pressure drop failed. It now continues until both constraints pass. For three passes, stopping at 45 plates misses the feasible 49-plate unit.

For uneven pass groups, pressure drop now sums the channel and port loss of each actual pass. The old version used the first pass channel count for all passes. The 59-plate two-pass unit has 15/14 channels per pass on each side, so using a single count biases the result. This retains the original model assumption of equal channel flow within each pass and a port-loss factor per pass. Port-loss model uncertainty remains unresolved.

A separate minimality enumeration tests every admissible equal-pass count for every integer plate count from 3 to 49, including even counts. It eliminates hydraulically impossible cases before thermal solution; only 49 plates/3 passes is feasible. This proves minimality within that family, including higher pass counts, but excludes unequal hot/cold pass layouts. Unequal layouts need independent validation by the core-model owner.

Seven checks cover energy conservation, grid refinement, approximate epsilon-NTU agreement, monotonic duty, actual pass hydraulic summation, isothermal equilibrium, and search continuation after pressure failure. Epsilon-NTU agreement within 3% is a limiting comparison, not exact analytical equivalence: the distributed model has finite channel/end effects. Model area is (N-2)LW, the number of internal heat-transfer plates; capstone area accounting uses a different convention.

The supplied inputs.py was retained, with only three optional correlation uncertainty fields added. Stream data agree with capstone Tables 9.1 and 9.2 (PDF pp. 11-12). The energy-balance error denominator is guarded at zero duty. No temperature-dependent property data were fabricated.

## Sensitivity scope and ranges

All factors are independent uniform scenario variables. These provisional ranges are **not literature-validated confidence bounds**. Their purpose is to deliver a working, auditable analysis while awaiting Cristina's parameter table and Chris's variable-property interface.

| Factor | Range | Basis |
|---|---|---|
| Nusselt coefficient multiplier | 0.8 to 1.2 | Provisional +/-20% scenario |
| Reynolds exponent | 0.60 to 0.70 | Provisional +/-0.05 scenario |
| Hot fouling resistance | 0 to 2/30000 m2 K/W | Clean to twice capstone value |
| Cold fouling resistance | 0 to 2/10000 m2 K/W | Clean to twice capstone value |
| Plate gap | 2 to 5 mm | Proposal section 5 |
| Cold viscosity | 0.7 to 1.3 times 0.00051 Pa s | Provisional property scenario |
| Hot inlet temperature | 85 to 95 C | Proposal section 5 |
| Hot flow | 0.85 to 1.15 times nominal | Proposal section 5 |
| Plate conductivity | 14 to 19 W/m K | Provisional continuous scenario, not material selection |
| Friction multiplier | 0.8 to 1.2 | Provisional +/-20% scenario |

The coefficient and Reynolds exponent vary independently here; a fitted covariance would require a different uncertainty formulation. Oil fraction, viscosity regression parameters, chevron angle and Kumar/Martin model choice are absent because the supplied model has no such interfaces or validated data. A viscosity multiplier cannot substitute for an oil-composition model. Neither a cleaning interval nor the conservativeness of constant properties can be inferred from these runs.

Morris uses 32 trajectories and four levels. All ten factors remain in the Sobol study, avoiding arbitrary removal based on a small screening run. For duty and cold outlet, rankings coincide because they are affine transformations at fixed cold heat-capacity rate. ST-S1 suggests interactions or nonlinear structure only relative to sampling uncertainty. The fraction meeting constraints in the structured samples is descriptive, not a reliability probability.

## Files and handoff

- run.py: batch entry point.
- design_search.py and check_minimum.py: design enumeration and minimum proof.
- sensitivity.py: local derivatives, Morris and Sobol analysis, confidence intervals, grid checks.
- test_model.py: seven verification checks.
- results/: machine-readable values and reproducible samples.
- figures/: duty sweep, temperature profiles, Morris and Sobol figures.
- report_section.tex: report section suitable for integration into Overleaf.

Original downloads are unchanged. The solution is maintained on a separate review branch. No claims of personal authorship or completed team review were added. Git commits and peer review should follow the team's allocation agreement after you review the work. The source notebook is retained as supplied; its equations use the updated imported modules.

## Sources and AI disclosure

Project sources: Teamallocation.docx; chrisproposal.pdf sections 4-5; DESIGN OF PLATE HEAT EXCHANGER.pdf Tables 9.1-9.2; supplied Python and README files. Numerical methods follow the official SALib API: https://salib.readthedocs.io/en/stable/api.html . Package versions used: Python 3.12, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, SALib 1.6.0.

AI assistance: Codex reviewed the supplied files, corrected search and pass hydraulics, wrote the sensitivity workflow and additional checks, executed calculations, and drafted this explanation and report section. Ben should inspect the implementation and understand the assumptions before presenting the work. No statement that Ben personally performed these steps has been invented.

## Executed sensitivity findings

Cold outlet temperature leading total-effect indices at N=512:

- gap: ST=0.270, 95% bootstrap half-width 0.034; S1=0.259.
- re_exponent: ST=0.237, 95% bootstrap half-width 0.031; S1=0.231.
- hot_flow: ST=0.225, 95% bootstrap half-width 0.029; S1=0.217.
- hot_T: ST=0.181, 95% bootstrap half-width 0.025; S1=0.181.
- nu_scale: ST=0.059, 95% bootstrap half-width 0.008; S1=0.063.

Sampling comparison (maximum absolute index change across factors):

- T_c_out: S1 0.005; ST 0.004.
- Q: S1 0.005; ST 0.004.
- dP_h: S1 0.005; ST 0.013.
- dP_c: S1 0.007; ST 0.017.

These differences and the retained confidence intervals define the precision of this preliminary study; they do not establish convergence for every factor.

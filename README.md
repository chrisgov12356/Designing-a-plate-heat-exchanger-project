
Team Members -Chris, Christina and Ben
# Designing-a-plate-heat-exchanger-project
In this work, we revisit a hand-calculated plate heat exchanger sizing for heating up a miscella from 10℃ to 70℃. We will go a step further by doing a sensitivity analysis.
Initial model will attempt to confirm predicted success in heating the mixture to the target temperature using the previously-calculated heat exchanger parameters. Next step will include a sensitivity analysis which can be used to determine robustness of the heat exchanger design by modeling the outcome of the unit operation when certain input variables are changed (e.g. oil:hexane ration in input stream, adding or removing plates, changing flow rates).

*Inputs:*
  - Micellar mixture composition​
    - Rice bran oil micelles suspended in liquid hexane​ (approx. 7 wt%​ oil)
  - Corrugation​
  - Dimensions​
  - Flow rate​
  - Input pressure​
  - Metal properties

*Relevant Physics:*
  - Diffusion​
  - Heat capacity​
  - Conduction​
  - Convection​
  - Fluid dynamics​
  - Heat exchange correlations

*Outputs:*
  - Temperatures​
  - Flow rates​
  - Phase separation​ (to be avoided; will enter flash tank in next step)​
  - Pressure drop across heat exchanger​
  - Pumping cost​
  - Heating cost


**Model #1**
Confirming design of plate-and-frame heat exchanger.

Locked-in parameters/assumptions:
  - Oil content = 7 wt% in incoming stream
  - Incoming stream starts at temperature of 10 degrees C
  - Outgoing stream will reach 70 degrees C
  - Heating fluid is water entering the heat exchanger at 90 degrees C
  - Plate material will not be changed (we will define the plate material to be either Duplex 2205 or 316L SS)
  - No phase change will occur (both oil and hexane remain liquid inside heat exchanger; subsequent step is a flash tank in which the hexane will vaporize)
  - For simplicity heat exchanger is assumed to be well-insulated, therefore no heat is lost to the surrounding environment
​​

**Model #2**
Sensitivity analysis to determine robustness of heat exchanger design.

Locked-in parameters/assumptions:
  - Plate material will not be changed (we will define the plate material to be either Duplex 2205 or 316L SS)
  - No phase change will occur (both oil and hexane remain liquid inside heat exchanger; subsequent step is a flash tank in which the hexane will vaporize)
  - For simplicity heat exchanger is assumed to be well-insulated, therefore no heat is lost to the surrounding environment

Variable parameters/conditions:
  - Oil content in incoming stream (fluctuating > and < 7 wt%)
  - Starting temperature of incoming stream
  - Starting temperature of heating medium (hot water)
  - Flow rate of oil/hexane stream through heat exchanger
  - Flow rate of hot water through heat exchanger
  - Number of plates used
​​​

=======


**Files Included in GitHub Package**
  - model.ipynb: this file is the main interactive Python notebook that contains the code we have been writing to generate and run the computational model for a plate heat exchanger design which would theoretically be used to pre-heat a mixture of rice bran oil and hexane before the stream enters a flash tank 
  - model.py: this file contains the straight Python code written for our model
  - phe.py: this file defining the heat exchanger parameters; number of plates, space between each plate, plate material, number of passes, countercurrent flow, etc.
  - test_model.py: contains the mathematical calculations that justify the sizing/parameters, energy draw, pressure drop across system for the heat exchanger design (from reference project paper)
  - design_search.py: this file will be used to compute alternative design specs using different input data and design criteria
  - Viscosity Estimation.ipynb: modeling rice bran oil viscosity and extrapolating to predict it at higher temps as well as comparing against viscosity data for similar vegetable oils that were measured across a broader temp range which spans over the temps we needed rice bran oil viscosity data for
​​​ Complete Use of AI section 
The concept and design was by the team members including the properties and the type of modeling  while Claude AI was used in helping calculate and structure the model

=======

## Ben's contribution

**Benjamin Uloh — design search, verification and sensitivity analysis**

My responsibility is to find the smallest plate count and pass arrangement that reaches a miscella outlet temperature of at least 70 °C while keeping the pressure drop on each side at or below 100 kPa. I also maintain the command-line workflow, produce result figures, and use local sensitivities, Morris screening and Sobol indices to identify the inputs that most affect performance.

### Approach and uncertainty

I will first use the constant-property model to rate the capstone's 13-plate unit, then enumerate candidate designs and accept a design only when both the thermal and hydraulic constraints pass. Verification covers energy conservation, grid refinement, approximate agreement with the counterflow effectiveness–NTU solution, and pressure losses calculated from each pass's actual channel count. The design search must continue after a thermally sufficient design fails the pressure-drop limit.

The initial sensitivity scenarios are hot-water inlet temperature of 85–95 °C, hot-water flow within ±15% of nominal, and plate gap of 2–5 mm, from section 5 of Chris's proposal. Additional provisional scenarios are a Nusselt coefficient multiplier of 0.8–1.2, Reynolds exponent of 0.60–0.70, fouling resistance from zero to twice each capstone nominal value, and miscella viscosity within ±30% of the capstone value of 0.00051 Pa s. These are exploration ranges, not measured confidence intervals; I will revise them using Christina's property data and uncertainty table before drawing final sensitivity conclusions.

The [design-search and preliminary sensitivity branch](https://github.com/chrisgov12356/Designing-a-plate-heat-exchanger-project/tree/ben/design-search-sensitivity/ben_solution) contains a self-contained implementation, seven verification checks, result figures and a report section. It uses constant properties and provisional uncertainty ranges; it still needs team review and integration with the variable-property model. My review responsibility is Chris's model code; Christina reviews my work.

### References supporting my work

- **Governor (2022), Design of Plate Heat Exchanger, chapter 9 of the KNUST capstone report:** stream properties, geometry, and hand calculations for the initial rating comparison.
- **Gut and Pinto (2003), Modeling of plate heat exchangers with generalized configurations:** channel/pass modeling framework for comparing configurations. [DOI](https://doi.org/10.1016/S0017-9310(03)00040-1).
- **Herman and Usher (2017), SALib: An open-source Python library for Sensitivity Analysis:** Morris and Sobol implementations for the sensitivity workflow. [Paper](https://joss.theoj.org/papers/10.21105/joss.00097).

### Use of AI for Ben's contribution

Codex assisted with the search and pass-pressure-loss corrections, sensitivity scripts, numerical execution, figures and this README contribution. The executed checks include energy conservation, grid convergence, approximate effectiveness–NTU agreement, increasing duty with plate count, pass-loss summation, isothermal equilibrium, and continued search after a pressure failure. These checks establish numerical consistency, not experimental validation; the assumptions, ranges and interpretations require my review before submission.

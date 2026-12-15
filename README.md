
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


**Files Included in GitHub Package**
  - model.ipynb: this file is the main interactive Python notebook that contains the code we have been writing to generate and run the computational model for a plate heat exchanger design which would theoretically be used to pre-heat a mixture of rice bran oil and hexane before the stream enters a flash tank 
  - model.py: this file contains the straight Python code written for our model
  - phe.py: this file defining the heat exchanger parameters; number of plates, space between each plate, plate material, number of passes, countercurrent flow, etc.
  - test_model.py: contains the mathematical calculations that justify the sizing/parameters, energy draw, pressure drop across system for the heat exchanger design (from reference project paper)
  - design_search.py: this file will be used to compute alternative design specs using different input data and design criteria
  - Viscosity Estimation.ipynb: modeling rice bran oil viscosity and extrapolating to predict it at higher temps as well as comparing against viscosity data for similar vegetable oils that were measured across a broader temp range which spans over the temps we needed rice bran oil viscosity data for
​​​ Complete Use of AI section 
The concept and design was by the team members including the properties and the type of modeling  while Claude AI was used in helping calculate and structure the model


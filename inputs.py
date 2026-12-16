"""
inputs.py
Stream properties, plate geometry and design limits for the plate heat
exchanger, taken from the capstone design (Governor, KNUST 2022, Ch. 9).

Properties are constant over the temperature range and equal to the
capstone's values. They are kept on purpose: the constant-property model
reproduces the capstone calculation it is checking. The temperature-dependent
properties, on the team's own 7 wt% oil data, are in properties.py.
"""
from dataclasses import dataclass


@dataclass
class Stream:
    name: str
    m: float      # mass flow rate, kg/s
    T_in: float   # inlet temperature, deg C
    cp: float     # specific heat capacity, J/(kg K)
    rho: float    # density, kg/m^3
    mu: float     # dynamic viscosity, Pa s
    k: float      # thermal conductivity, W/(m K)

    @property
    def Pr(self):
        """Prandtl number."""
        return self.cp * self.mu / self.k

    @property
    def C(self):
        """Heat-capacity rate, W/K."""
        return self.m * self.cp


@dataclass
class Design:
    n_plates: int = 13        # total plates (capstone final design)
    passes_h: int = 1         # passes on the hot side
    passes_c: int = 1         # passes on the cold side
    L: float = 1.5            # effective plate length, m
    W: float = 0.5            # effective plate width, m
    b: float = 3e-3           # plate gap, m
    t: float = 0.75e-3        # plate thickness, m
    k_w: float = 19.0         # duplex 2205 conductivity, W/(m K)
    R_f_h: float = 1 / 30000  # fouling resistance, process water, m^2 K/W
    R_f_c: float = 1 / 10000  # fouling resistance, light organic, m^2 K/W
    d_port: float = 0.100     # port diameter, m
    # Correlation uncertainty knobs (sensitivity analysis only; defaults give
    # the capstone correlations Nu = 0.26 Re^0.65 Pr^0.4 and j_f = 0.6 Re^-0.3
    # exactly; see phe.py)
    nu_mult: float = 1.0      # multiplier on Nu
    re_exp: float = 0.65      # Reynolds exponent in Nu
    jf_mult: float = 1.0      # multiplier on the friction factor j_f

    @property
    def D_e(self):
        """Hydraulic diameter of a channel, m."""
        return 2 * self.b

    @property
    def A_c(self):
        """Flow cross-section of one channel, m^2."""
        return self.b * self.W

    @property
    def area(self):
        """Heat-transfer area, m^2 (the two end plates do not transfer heat)."""
        return (self.n_plates - 2) * self.W * self.L


# Cold stream: hexane-oil miscella, 30,877.71 kg/h (capstone Table 9.1)
COLD = Stream("miscella", 30877.71 / 3600, 10.0, 2260.0, 660.0, 5.1e-4, 0.126)

# Hot stream: process water from condensers, 15,823.95 kg/h (capstone Table 9.2)
HOT = Stream("hot water", 15823.95 / 3600, 90.0, 4200.0, 980.9, 5.829e-4, 0.607)

T_C_TARGET = 70.0   # required miscella outlet temperature, deg C
DP_LIMIT = 100e3    # allowable pressure drop on each side, Pa

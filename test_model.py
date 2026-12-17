"""
test_model.py
Verification checks for the plate heat exchanger model.

Run:  python test_model.py      (or: python -m pytest test_model.py)
"""
from dataclasses import replace

from inputs import Design
from phe import rate_lumped, rate_distributed

BASE = Design()


def test_energy_balance_closes():
    """Heat lost by hot water equals heat gained by miscella."""
    for P in (1, 2, 3):
        d = replace(BASE, n_plates=41, passes_h=P, passes_c=P)
        assert rate_distributed(d)["balance_error"] < 1e-8


def test_grid_convergence():
    """Duty changes by less than 0.01 % when the grid is refined 10 -> 160 cells."""
    q10 = rate_distributed(BASE, M=10)["Q"]
    q160 = rate_distributed(BASE, M=160)["Q"]
    assert abs(q10 - q160) / q160 < 1e-4


def test_agrees_with_epsilon_ntu():
    """Distributed model within 3 % of ideal-counterflow epsilon-NTU (1 pass)."""
    for n in (13, 41, 111):
        d = replace(BASE, n_plates=n)
        ql, qd = rate_lumped(d)["Q"], rate_distributed(d)["Q"]
        assert abs(ql - qd) / qd < 0.03


def test_more_plates_more_duty():
    """Duty increases monotonically with plate count."""
    Q = [rate_distributed(replace(BASE, n_plates=n), M=20)["Q"] for n in range(5, 61, 4)]
    assert all(b > a for a, b in zip(Q, Q[1:]))


def test_pressure_drop_uses_each_pass_channel_count():
    """Unequal passes: dP is summed pass by pass, and equal passes reduce to
    the textbook form 8 j_f (L N_pass / D_e) rho u^2 / 2 + port losses."""
    import numpy as np
    from inputs import COLD
    from phe import film_coefficient, pressure_drop
    # 45 plates, 3 passes: 22 cold channels split into passes of 7, 7 and 8
    r = rate_distributed(replace(BASE, n_plates=45, passes_h=3, passes_c=3), M=10)
    assert sorted(r["channels_per_pass"]["c"]) == [7, 7, 8]
    # per-pass sum lies strictly between "all passes 8 wide" and "all 7 wide"
    assert (pressure_drop(COLD, BASE, [8, 8, 8]) < r["dP_c"]
            < pressure_drop(COLD, BASE, [7, 7, 7]))
    # equal passes: matches the closed form
    u, Re, _ = film_coefficient(COLD, BASE, 10)
    u_port = COLD.m / (COLD.rho * np.pi * BASE.d_port**2 / 4)
    closed = (8 * 0.6 * Re**-0.3 * (BASE.L * 2 / BASE.D_e) * COLD.rho * u**2 / 2
              + 1.3 * COLD.rho * u_port**2 / 2 * 2)
    assert abs(pressure_drop(COLD, BASE, [10, 10]) - closed) / closed < 1e-12


def test_design_search_returns_smallest_feasible():
    """Each returned design meets both limits, and the next smaller plate count
    with the same passes does not (the search continues past dP failures)."""
    from design_search import smallest_design, meets_constraints
    for e in smallest_design(max_passes=3):
        if e["n"] is None:
            continue
        assert all(meets_constraints(e["r"]))
        assert e["n"] >= e["n_thermal"]
        n_prev = e["n"] - 2
        if n_prev >= 2 * e["passes"] + 1:
            d = replace(BASE, n_plates=n_prev, passes_h=e["passes"], passes_c=e["passes"])
            assert not all(meets_constraints(rate_distributed(d)))


def test_design_search_rates_each_design_once():
    """Thermal and joint-constraint searches share expensive solver results."""
    from collections import Counter
    from design_search import smallest_design
    calls = Counter()

    def rate(d):
        calls[d.n_plates] += 1
        return dict(T_c_out=71.0 if d.n_plates >= 13 else 69.0,
                    dP_h=1.0, dP_c=1.0)

    result = smallest_design(max_plates=21, max_passes=1, rate=rate)[0]
    assert result['n_thermal'] == result['n'] == 13
    assert calls and max(calls.values()) == 1


def test_design_search_includes_one_channel_per_pass():
    """Do not skip feasible small designs with one channel in every pass."""
    from design_search import smallest_design

    def rate(d):
        return dict(T_c_out=71.0, dP_h=1.0, dP_c=1.0)

    results = smallest_design(max_plates=9, max_passes=3, rate=rate)
    assert [(e['passes'], e['n']) for e in results] == [(1, 3), (2, 5), (3, 7)]
    # Also exercise the actual channel layout at the new lower bound.
    from phe import channel_layout
    for e in results:
        d = replace(BASE, n_plates=e['n'], passes_h=e['passes'], passes_c=e['passes'])
        kind, pass_of, _ = channel_layout(d)
        for stream in 'hc':
            for p in range(e['passes']):
                assert sum(k == stream and q == p for k, q in zip(kind, pass_of)) == 1


def test_variable_model_reduces_to_constant():
    """With constant property functions, the variable-property solver reproduces
    the constant-property model exactly."""
    import properties
    from inputs import HOT, COLD
    from phe_variable import rate_variable
    for P, n in ((1, 13), (3, 31)):
        d = replace(BASE, n_plates=n, passes_h=P, passes_c=P)
        rc = rate_distributed(d, M=20)
        rv = rate_variable(d, hot_props=properties.constant(HOT),
                           cold_props=properties.constant(COLD), M=20)
        assert abs(rv["Q"] - rc["Q"]) / rc["Q"] < 1e-9
        assert abs(rv["dP_c"] - rc["dP_c"]) / rc["dP_c"] < 1e-9


def test_variable_model_energy_and_grid():
    """Variable properties: enthalpy balance closes, and the duty changes by less
    than 0.01 % when the grid is refined from 20 to 80 cells."""
    from phe_variable import rate_variable
    d = replace(BASE, n_plates=31, passes_h=2, passes_c=2)
    r20, r80 = rate_variable(d, M=20), rate_variable(d, M=80)
    assert r20["balance_error"] < 1e-6 and r80["balance_error"] < 1e-6
    assert abs(r20["Q"] - r80["Q"]) / r80["Q"] < 1e-4


def test_variable_model_agrees_with_solve_bvp():
    """Single pass, variable properties: the distributed model is within 3 % of an
    independent two-stream counterflow solution from scipy's solve_bvp."""
    from phe_variable import rate_variable, rate_bvp_single_pass
    for n in (13, 41, 111):
        d = replace(BASE, n_plates=n)
        qv, qb = rate_variable(d)["Q"], rate_bvp_single_pass(d)["Q"]
        assert abs(qv - qb) / qb < 0.03


def test_hexane_vapour_pressure_reproduces_boiling_point():
    """The Antoine equation used in the boiling check gives 1 atm at hexane's
    normal boiling point (68.7 C), and the oil lowers the bubble pressure only
    slightly (it is under 1 mol % of the miscella)."""
    import properties
    assert abs(properties.hexane_vapour_pressure(68.73) - 101325) / 101325 < 0.005
    ratio = properties.miscella_bubble_pressure(70.0) / properties.hexane_vapour_pressure(70.0)
    assert 0.99 < ratio < 1.0


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(f"PASS  {name}")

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




def test_unequal_pass_pressure_sum():
    from inputs import HOT, COLD
    from phe import channel_layout, pressure_drop
    d=replace(BASE,n_plates=59,passes_h=2,passes_c=2)
    kinds,passes,_=channel_layout(d)
    r=rate_distributed(d)
    for kind,stream in [('h',HOT),('c',COLD)]:
        counts=[sum(k==kind and p==q for k,p in zip(kinds,passes)) for q in range(2)]
        assert sorted(counts)==[14,15]
        expected=sum(pressure_drop(stream,d,1,n) for n in counts)
        assert abs(r['dP_'+kind]-expected)<1e-8


def test_uniform_temperature_is_equilibrium():
    from inputs import HOT,COLD
    r=rate_distributed(BASE,replace(HOT,T_in=50),replace(COLD,T_in=50))
    assert abs(r['T_c_out']-50)<1e-9
    assert abs(r['T_h_out']-50)<1e-9


def test_search_continues_after_pressure_failure():
    import design_search as ds
    original=ds.rate_distributed
    try:
        ds.rate_distributed=lambda d: {'T_c_out':71,'dP_h':1,'dP_c':2e5 if d.n_plates<9 else 1}
        r=ds.smallest_design(max_plates=11,max_passes=1)
        assert r[0][1]==9
    finally:
        ds.rate_distributed=original


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print(f"PASS  {name}")

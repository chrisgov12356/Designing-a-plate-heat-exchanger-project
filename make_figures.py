"""
make_figures.py
Regenerate every figure and results table used in the report, in order.

Run:  python make_figures.py           everything (about 8 min on 8 cores)
      python make_figures.py --quick   smoke test (overwrites the sensitivity
                                       results; rerun without --quick after)

Each step is one of the project scripts, run from this folder:
  test_model.py               10 verification checks (stops here if any fail)
  model.py                    figures/temperature_profiles.png
  design_search.py            figures/duty_vs_plates.png, results/scenarios.csv
  phe_variable.py             constant vs variable properties (printed)
  capstone_check.py           results/capstone_check.csv
  boiling_check.py            results/boiling.csv
  diagrams.py                 figures/diagrams_*.png
  sensitivity.py              figures/sensitivity_*.png, results/sensitivity_*.csv
"""
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    quick = "--quick" in sys.argv
    steps = [
        ["test_model.py"],
        ["model.py"],
        ["design_search.py", "--scenarios"],
        ["phe_variable.py"],
        ["capstone_check.py"],
        ["boiling_check.py"],
        ["diagrams.py"],
        ["sensitivity.py"] + (["--quick"] if quick else []),
    ]
    env = dict(os.environ, MPLBACKEND="Agg")      # save figures without opening windows
    t_all = time.perf_counter()
    for step in steps:
        t0 = time.perf_counter()
        print(f"\n===== python {' '.join(step)}", flush=True)
        subprocess.run([sys.executable, *step], cwd=HERE, env=env, check=True)
        print(f"----- {step[0]} done in {time.perf_counter() - t0:.0f} s", flush=True)
    print(f"\nAll figures and tables regenerated in {time.perf_counter() - t_all:.0f} s.")
    if quick:
        print("Quick mode: the sensitivity results are a smoke test. "
              "Run without --quick for the report numbers.")


if __name__ == "__main__":
    main()

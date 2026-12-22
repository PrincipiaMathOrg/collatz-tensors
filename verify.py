"""Run all finite examples and checks with assertions enabled."""
from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    for name in ("examples", "crossings", "atgd_reversal_semigroup",
                 "atgd_substitution_tensor", "atgd_return_incidence",
                 "paper_cases", "signed_transfer", "expanded_transfer",
                 "seven_transfer", "return_paths", "extremal_words",
                 "ordered_cuts", "growing_repetitions", "panel_multipliers",
                 "inverse_histories", "paired_bases", "cycle_controls",
                 "survival", "basin_tensors", "inverse_clocks",
                 "annulus", "vertical", "cyclic_algebra", "erased_readings",
                 "central_grid", "critical_bridges", "shifted_crossing",
                 "angular_trace"):
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, "-E", "-B", f"checks/{name}.py"],
                       cwd=root, check=True)
    print("All finite checks passed.")

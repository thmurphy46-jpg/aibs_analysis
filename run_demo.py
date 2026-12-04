"""
run_demo.py
===========
Runs all three analyses on synthetic data (no internet needed) by calling
each script with --synthetic. Outputs go to results/.

The synthetic scores only show that the code runs: each generator plants
exactly the effect its test looks for (see REVIEW.md section 1).

Real data: see HANDOFF.md. The full-isocortex tables are bundled in data/,
so `python make_figures.py` rebuilds every figure without downloading.
"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    ("H1 bilateral asymmetry", "bilateral_analysis.py"),
    ("H2 graph brokers", "graph_analysis.py"),
    ("H3 laminar terminals", "layer_analysis.py"),
]

failed = []
for i, (name, script) in enumerate(STEPS, 1):
    print("=" * 65)
    print(f"[{i}/{len(STEPS)}] {name}: {script} --synthetic")
    print("=" * 65, flush=True)
    rc = subprocess.call([sys.executable, os.path.join(HERE, script), "--synthetic"],
                         cwd=HERE)
    if rc != 0:
        failed.append(script)

print("\nAll synthetic demos finished." if not failed
      else f"\nFAILED: {', '.join(failed)}")
sys.exit(1 if failed else 0)

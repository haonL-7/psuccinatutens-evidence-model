# -*- coding: utf-8 -*-
"""Run the whole pipeline in order: data checks -> searches -> table -> docx."""
import subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["01_prepare.py", "02_search.py", "02b_extra.py", "03_table.py", "04_docx.py"]

t0 = time.time()
for step in STEPS:
    t = time.time()
    print(f"\n=== {step} ===", flush=True)
    subprocess.run([sys.executable, str(HERE / step)], check=True, cwd=HERE.parent)
    print(f"--- {step}: {time.time() - t:.1f} s", flush=True)
print(f"\nwhole pipeline: {time.time() - t0:.1f} s")

"""Run every experiment in order and rebuild all figures.

    python experiments/run_all.py            # full run, roughly 20 minutes
    python experiments/run_all.py --quick    # a tenth of the replicates
    python experiments/run_all.py --plot-only

Extra arguments are passed straight on to the individual scripts.
"""

import subprocess
import sys
import time
from pathlib import Path

here = Path(__file__).parent
scripts = sorted(here.glob("[0-9][0-9]_*.py"))

start = time.time()
for script in scripts:
    print(f"\n== {script.name}", flush=True)
    subprocess.run([sys.executable, script.name, *sys.argv[1:]], cwd=here, check=True)
print(f"\nall done in {(time.time() - start) / 60:.1f} min")

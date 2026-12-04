"""Run notebook_simplified.ipynb once per parameter set and save its results for notebook_compare_sets.ipynb.

For every set it writes, in report/sets/:
- <set>.csv      the summary table of the notebook (all metrics of groups A-C, with model value, target and pass)
- <set>.pkl      the current-clamp traces of B1 (current steps), B2 (single AP) and C1 (trains), and the parameters
- <set>.ipynb    the executed notebook, with all its figures

Usage (from simulate/, with the ataxia_env python):
    python run_sets.py                      # every set in parameters/
    python run_sets.py params params_modh   # only these sets
"""
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import nbformat
from nbclient import NotebookClient

SIM = Path(__file__).resolve().parent
OUT = SIM / "report" / "sets"
NOTEBOOK = SIM / "notebook_simplified.ipynb"

# Cell appended to the notebook: saves the summary table and the traces of B1, B2 and C1
SAVE_CELL = """
import pickle
summary.to_csv(r"{out}/{ps}.csv", index=False)
with open(r"{out}/{ps}.pkl", "wb") as f:
    pickle.dump({{"param_set": param_set, "PARAMS": PARAMS, "B1": res, "B2": ap, "C1": tr}}, f)
"""


def run(ps):
    nb = nbformat.read(NOTEBOOK, as_version=4)
    cell = next(c for c in nb.cells if "param_set = " in c.source)
    cell.source = re.sub(r'^param_set = "[^"]+"', f'param_set = "{ps}"', cell.source, flags=re.M)
    nb.cells.append(nbformat.v4.new_code_cell(SAVE_CELL.format(out=OUT, ps=ps)))
    t = time.time()
    NotebookClient(nb, timeout=3600, kernel_name="python3", resources={"metadata": {"path": str(SIM)}}).execute()
    nbformat.write(nb, OUT / f"{ps}.ipynb")
    return f"{ps}: done in {time.time() - t:.0f} s"


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    sets = sys.argv[1:] or sorted(p.stem for p in (SIM / "parameters").glob("params*.py"))
    with ProcessPoolExecutor(max_workers=4) as pool:      # one Jupyter kernel per set
        for msg in pool.map(run, sets):
            print(msg, flush=True)

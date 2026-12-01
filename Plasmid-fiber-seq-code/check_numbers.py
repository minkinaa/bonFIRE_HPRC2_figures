"""Check every recomputed number against the values printed in the published figures and legends.

expected_numbers.tsv lists each number as it appears in the figure ("figure"), its legend ("legend") or the Methods
("methods"); statistics.py of each figure writes output/<figure>/statistics.tsv. Exits 1 on any mismatch.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
exp = pd.read_csv(ROOT / "expected_numbers.tsv", sep="\t", dtype=str)
got = pd.concat([pd.read_csv(ROOT / "output" / f / "statistics.tsv", sep="\t", dtype=str).assign(figure=f)
                 for f in exp.figure.unique()])
m = exp.merge(got[["figure", "panel", "key", "printed"]], on=["figure", "panel", "key"], how="left",
              suffixes=("_expected", "_recomputed"))
m["ok"] = m.printed_expected == m.printed_recomputed
for r in m.itertuples():
    print(f"{'ok ' if r.ok else 'BAD'}  {r.figure:<21} {r.panel}  {r.key:<62} {r.printed_expected:<28}"
          + ("" if r.ok else f" recomputed: {r.printed_recomputed}"))
print(f"\n{m.ok.sum()} of {len(m)} numbers match the published figures, legends and Methods.")
sys.exit(0 if m.ok.all() else 1)

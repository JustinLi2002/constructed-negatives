"""Post hoc diagnostic (decided 2026-12-01 after g02 results): follow-up GAF without the
UniProt-assigned EXP lines, which rose from 5 lines at t0 to 14,049 at t1 (mostly CC
subcellular locations dated 2024-2025), to see whether the O/U contrast depends on them.
Writes work/gaf_t1noUPEXP.parquet; g02_counts.py is then run unchanged with --t1 t1noUPEXP.
Usage: python -I g03_posthoc_filter_t1.py <work_dir>
"""
import sys
from pathlib import Path
import pandas as pd
w = Path(sys.argv[1])
g1 = pd.read_parquet(w / "gaf_t1.parquet")
drop = (g1.evid == "EXP") & (g1.assigned_by == "UniProt")
print(f"dropping {int(drop.sum()):,} of {len(g1):,} follow-up lines")
g1[~drop].to_parquet(w / "gaf_t1noUPEXP.parquet", index=False)

"""Compare a fresh run against frozen numerical outputs (all CSVs, including labels)."""
import sys
from pathlib import Path
import pandas as pd
reference, regenerated=map(Path,sys.argv[1:3])
for f in sorted([*reference.glob('*.csv'),*reference.glob('*.csv.gz')]):
 pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(regenerated/f.name),check_exact=False,rtol=1e-9,atol=1e-10)
 print(f.name,'PASS')

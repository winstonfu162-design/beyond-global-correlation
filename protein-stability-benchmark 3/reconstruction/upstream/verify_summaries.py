from pathlib import Path
import sys,pandas as pd
R=Path(__file__).resolve().parent.parent
for expected in sorted((R/'expected').rglob('*.csv')):
 rel=expected.relative_to(R/'expected')
 if '--core-only' in sys.argv and 'RaSP_overlap' in str(rel):
  print('NOT VERIFIED in core-only:',rel);continue
 actual=R/rel
 a=pd.read_csv(actual);b=pd.read_csv(expected)
 pd.testing.assert_frame_equal(a,b,check_dtype=False,atol=1e-10,rtol=0)
 print('PASS',rel,len(a),'rows')

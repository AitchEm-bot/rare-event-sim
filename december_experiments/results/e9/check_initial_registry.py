import json,math,sys
from pathlib import Path
import pandas as pd
r=Path(__file__).resolve().parents[1];bad=0
for entry in json.loads((r/'e9/initial_registry.json').read_text()):
 try:
  d=pd.read_csv(r/entry['file'])
  for k,v in entry['filters'].items():d=d[d[k]==v]
  assert len(d)==1,f'expected one row, found {len(d)}'
  a=float(d.iloc[0][entry['column']]); assert math.isclose(a,entry['expected'],rel_tol=0,abs_tol=entry['abs_tol']),a
  print('OK',entry['file'],entry['filters'],a)
 except Exception as e:bad+=1;print('FAIL',entry,e)
sys.exit(bool(bad))

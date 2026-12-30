"""Check candidate numerical claims against unique source rows; no source writes."""
import json,math,sys
from pathlib import Path
import pandas as pd
r=Path(__file__).resolve().parents[1];bad=0
entries=json.loads((r/'e9/closeout_registry.json').read_text())
for entry in entries:
    try:
        d=pd.read_csv(r/entry['file'])
        for k,v in entry['filters'].items():d=d[d[k]==v]
        assert len(d)==1,f'expected one row, found {len(d)}'
        actual=float(d.iloc[0][entry['column']])
        assert math.isclose(actual,entry['expected'],rel_tol=0,abs_tol=entry['abs_tol']),actual
        print('OK',entry['file'],entry['filters'],entry['column'],actual)
    except Exception as e:
        bad+=1;print('FAIL',entry,e)
print(f'{len(entries)-bad}/{len(entries)} candidate pilot values match; final manuscript manifest remains pending.')
sys.exit(bool(bad))

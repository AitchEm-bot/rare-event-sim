from pathlib import Path
import pandas as pd,json
R=Path(__file__).resolve().parents[1]
rows=[]
def register(path,filters,col,expected,tol,claim):
 rows.append(dict(file=path,filters=filters,column=col,expected=expected,abs_tol=tol,claim=claim,status='DERIVED'))
for k,v in [(5,.9949874686716791),(20,.9866469742302671),(40,.980576997884436)]:
 register('e3/U2_movement_summary.csv',{'K':k},'mean_original_positive_changed',v,1e-12,'U2 original-positive label changed fraction')
for k,v in [(5,.366770),(10,.349933),(20,.341400),(40,.341933)]:
 register('new_monitor_pilot/cell_summary.csv',{'K':k,'family':'core','method':'cusum','episode_rule':'run','window':'true'},'sens_mean',v,1e-6,'Core comparator pilot mean sensitivity (rounded)')
(R/'e9/initial_registry.json').write_text(json.dumps(rows,indent=2)+'\n')

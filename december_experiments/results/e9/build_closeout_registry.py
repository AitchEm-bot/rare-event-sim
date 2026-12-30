"""Candidate evidence registry; independent expected rounded claims from reviewed summaries."""
from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
rows=[]
def add(f,filters,c,expected,tol,claim):
    rows.append(dict(file=f,filters=filters,column=c,expected=expected,abs_tol=tol,claim=claim,status='DERIVED',use='pilot author review only'))
for k,v in [(5,.904),(10,.796),(20,.916),(40,.867)]:
    add('e1_e2_e8_pilot/reactivity_summary.csv',{'K':k,'family':'reactive'},'density_ratio_mean',v,.0005,'Reactive fitted pilot density ratio fails >1')
for k,v in [(5,-.042911),(10,-.058129),(20,.004096),(40,.000124)]:
    add('e4/pilot/tables/summary_estimates.csv',{'scenario':f'bj_e4_K{k}','horizon':30,'strategy':'cv','metric':'auroc','method':'lr'},'bias',v,.0000006,'LR CV AUROC bias, common grid H30')
for k,v in [(5,.9),(10,1),(20,1),(40,1)]:
    for field in ['ncv_covered_mean','naive_covered_mean']:
        add('validation_combined/pilot_summary.csv',{'K':k,'method':'lr'},field,v,1e-12,'LR patient-average Brier coverage in ten-replicate pilot')
for k,v in [(5,.020971),(10,.011281),(20,.033797),(40,.013227)]:
    add('validation_combined/pilot_summary.csv',{'K':k,'method':'lr'},'auc632plus_error_mean',v,.0000006,'.632+ LR AUROC error; ten-replicate pilot')
(R/'e9/closeout_registry.json').write_text(json.dumps(rows,indent=2)+'\n')

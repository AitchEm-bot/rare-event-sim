"""Separates event timing mass from risk-set depletion in archived timing mechanisms."""
from pathlib import Path
import sys
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent;repo=p.parent/'digital_twin_kidney-main';sys.path.insert(0,str(repo/'src'))
from restest import config as C
from restest.data import test_bundle,event_time_cdf
from restest.features import landmark_grid
from restest.metrics import auroc
def main():
 rows=[];sumrows=[]
 grids=C.load_grid(repo/'configs/grid.yaml')+C.load_grid(repo/'configs/grid_review.yaml')
 grids=list({s["name"]:s for s in grids}.values())
 for s in grids:
  name=s['name']
  if not (name in ('core_K5','core_K20','core_K40') or name.startswith(('timing50_','timingflat_'))):continue
  cfg=C.scenario_config(s); k=cfg['cohort']['n_events'];pr=k/cfg['cohort']['n_patients'];t=test_bundle(cfg,p/'calendar_cache');inst=t.lm[30];c=t.cohort
  days=landmark_grid(cfg,30);F=event_time_cdf(days,cfg);FH=event_time_cdf(days+30,cfg)
  numerator=pr*(FH-F);riskset=1-pr*F
  for day,num,rs in zip(days,numerator,riskset):
   z=inst.t==day;wa=inst.weight[z]
   y=inst.label[z]
   raw_atrisk=c.end_day>=day;raw_positive=c.event&(c.event_day>day)&(c.event_day<=day+30)
   rows.append(dict(scenario=name,K=k,timing_scale=cfg['events']['timing_scale_days'],day=day,event_mass_unconditional=num,riskset_fraction_theory=rs,conditional_risk_theory=num/rs,riskset_prevalence_sim=np.sum(c.weight[raw_positive])/np.sum(c.weight[raw_atrisk]),eligible_prevalence_sim=np.average(y,weights=wa) if len(y) else np.nan,eligible_rows_weighted=wa.sum()))
  desc=auroc(inst.label,-np.log(inst.t),inst.weight);asc=auroc(inst.label,np.log(inst.t),inst.weight)
  sumrows.append(dict(scenario=name,K=k,descending_auc=desc,ascending_auc=asc,sum=desc+asc))
  print(name,round(desc,5),round(asc,5),flush=True)
 pd.DataFrame(rows).to_csv(p/'timing_riskset_by_day.csv',index=False);pd.DataFrame(sumrows).to_csv(p/'calendar_slope_reference_auc.csv',index=False)
if __name__=='__main__':main()

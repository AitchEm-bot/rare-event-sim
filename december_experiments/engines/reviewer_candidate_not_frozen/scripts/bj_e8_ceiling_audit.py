"""All-event physiological/sampling ceiling, with alternative noisy oracle sensitivity."""
from pathlib import Path
import argparse,sys
import numpy as np,pandas as pd
from run_bj_variant_pilot import configs
from bj_e8_monitor import ceiling
from restest.data import test_bundle
def first_draw(c,mask):
 out=np.full(c.n,np.inf);np.minimum.at(out,c.d_pat[mask],c.d_day[mask]);out[~np.isfinite(out)]=np.nan;return out
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);frames=[]
 for cfg in configs():
  if cfg['scenario']['block']!='base':continue
  c=test_bundle(cfg,Path('../phase2/e1_e2_e8_pilot/cache')).cohort
  sigma=cfg['measurement']['sigma_w'];onset,A,B=ceiling(c,sigma);e=c.event
  # Baseline oracle removes generator's known baseline and drift, but not nuisance excursions and measurement noise.
  base=c.log_base[c.d_pat]+c.drift[c.d_pat]*(c.d_day-30)/365
  z=(c.d_logcr-base)/sigma
  obs=e[c.d_pat]&(z>=2)
  B_any=first_draw(c,obs&(c.d_day>=onset[c.d_pat]))
  B_afterA=first_draw(c,obs&(c.d_day>=A[c.d_pat]))
  d=pd.DataFrame(dict(K=cfg['cohort']['n_events'],pid=c.pid[e],weight=c.weight[e],onset=onset[e],diagnosis=c.event_day[e],A=A[e],B_noisefree=B[e],B_observed_onset=B_any[e],B_observed_after_A=B_afterA[e]))
  d['onset_to_A']=d.A-d.onset;d['A_to_B']=d.B_noisefree-d.A;d['B_to_diagnosis']=d.diagnosis-d.B_noisefree;d['A_to_B_noisy']=d.B_observed_after_A-d.A;d['B_noisy_to_diagnosis']=d.diagnosis-d.B_observed_after_A
  frames.append(d)
 out=pd.concat(frames,ignore_index=True);out.to_csv(a.out/'all_event_ceiling.csv',index=False)
 rows=[]
 for k,g in out.groupby('K'):
  w=g.weight;row={'K':k,'n_retained_events':len(g),'weighted_events':w.sum()}
  for m in ['A','B_noisefree','B_observed_onset','B_observed_after_A','onset_to_A','A_to_B','B_to_diagnosis','A_to_B_noisy','B_noisy_to_diagnosis']:
   ok=g[m].notna();row[m+'_defined_share']=np.average(ok,weights=w);row[m+'_mean_conditional_defined']=np.average(g.loc[ok,m],weights=w[ok]) if ok.any() else np.nan
  row['observed_before_A_share_all_events']=np.average(g.B_observed_onset<g.A,weights=w);rows.append(row)
 pd.DataFrame(rows).to_csv(a.out/'all_event_ceiling_summary.csv',index=False)
 print(pd.DataFrame(rows).to_string(index=False));return 0
if __name__=='__main__':raise SystemExit(main())

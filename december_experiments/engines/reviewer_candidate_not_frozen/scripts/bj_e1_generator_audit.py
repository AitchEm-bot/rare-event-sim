"""E1 generator diagnostic independent of expensive fitted-method comparisons."""
from pathlib import Path
import sys,argparse
import numpy as np,pandas as pd
from run_bj_variant_pilot import configs,diagnostic
from restest.data import dev_cohort
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);rs=[];ev=[]
 for cfg in configs():
  family=cfg['scenario']['block']
  if family not in ('reactive','sparse_triggered'):continue
  k=cfg['cohort']['n_events']
  for rep in range(1,11):
   c=dev_cohort(cfg,rep);assert c.event.sum()==k
   tag=dict(family=family,K=k,rep=rep);rs.append({**tag,**diagnostic(c)})
   for i in np.flatnonzero(c.event):
    dp=c.d_day[c.d_pat==i];delta=c.event_day[i]-dp
    ev.append(dict(**tag,pid=c.pid[i],diagnosis=c.event_day[i],onset=c.event_day[i]-c.prodrome_len[i],lag=c.prodrome_len[i],near_draws=((delta>=1)&(delta<=30)).sum(),prior_draws=((delta>=31)&(delta<=60)).sum(),near_persondays=np.clip(c.event_day[i]-30,0,30),prior_persondays=np.clip(c.event_day[i]-60,0,30)))
 pd.DataFrame(rs).to_csv(a.out/'replicate_diagnostic.csv',index=False);d=pd.DataFrame(ev);d.to_csv(a.out/'event_diagnostics.csv',index=False)
 assert len(d)==2*10*(5+10+20+40)
 pair=d.pivot(index=['K','rep','pid'],columns='family',values=['onset','diagnosis','lag']);assert (pair['onset'].reactive==pair['onset'].sparse_triggered).all()
 assert (pair['diagnosis'].reactive<=pair['diagnosis'].sparse_triggered).all()
 for (f,k),x in d.groupby(['family','K']):
  print(f,k,'n',len(x),'lag q25/median/q75',x.lag.quantile([.25,.5,.75]).to_list(),'density ratio', (x.near_draws.sum()/x.near_persondays.sum())/(x.prior_draws.sum()/x.prior_persondays.sum()),flush=True)
 return 0
if __name__=='__main__':raise SystemExit(main())

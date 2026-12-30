from pathlib import Path
import sys,argparse,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from restest import config as C,data as D
from restest.features import landmark_grid

def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True);rows=[]
 for sc in C.load_grid(ROOT/'configs/bj_e4.yaml'):
  cfg=C.scenario_config(sc)
  for rep in range(1,11):
   c=D.dev_cohort(cfg,rep);b=D.make_bundle(c,cfg);old=C.scenario_config({**sc,'overrides':{'cohort':sc['overrides']['cohort']}});o=D.make_bundle(c,old)
   for h in [14,30,60]:
    i=b.lm[h];assert np.all(i.t+h<=365) and len(i)==len(b.lm[60]);rows.append(dict(scenario=sc['name'],K=cfg['cohort']['n_events'],rep=rep,H=h,grid_days=len(landmark_grid(cfg,h)),last_landmark=int(i.t.max()),n_instances=len(i),n_positive=int(i.label.sum()),old_n_instances=len(o.lm[h]),old_n_positive=int(o.lm[h].label.sum()),observable_window_fraction=1.0))
 d=pd.DataFrame(rows);d.to_csv(a.out/'fixed_grid_counts.csv',index=False);print(d.groupby(['K','H'])[['n_instances','n_positive','old_n_instances','old_n_positive']].mean().to_string())
if __name__=='__main__':main()

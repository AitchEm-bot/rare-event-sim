"""Reconstruct U2 permutation movement (no model retraining); global landmark-row permutation."""
from pathlib import Path
import sys,argparse,numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from restest import config as C,data as D

def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--reps',type=int,default=20);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);rows=[]
 for k in [5,20,40]:
  cfg=C.scenario_config(dict(name=f'core_K{k}',overrides={'cohort':{'n_events':k}},horizons=[30]));
  for r in range(1,a.reps+1):
   inst=D.make_bundle(D.dev_cohort(cfg,r),cfg).lm[30];y=inst.label;idx=np.random.default_rng(10000+r).permutation(len(y));zz=y[idx];assert y.sum()==zz.sum();positive=y==1
   rows.append(dict(K=k,rep=r,n=len(y),n_positive=int(positive.sum()),index_moved=float(np.mean(idx!=np.arange(len(y)))),label_changed=float(np.mean(zz!=y)),positive_moved_to_negative=float(np.mean(zz[positive]==0)) if positive.any() else np.nan,new_positive_other_patient=float(np.mean(inst.pat[idx[zz==1]]!=inst.pat[zz==1])) if zz.any() else np.nan))
 d=pd.DataFrame(rows);d.to_csv(a.out/'U2_permutation_movement.csv',index=False);s=d.groupby('K').agg(reps=('rep','count'),mean_index_moved=('index_moved','mean'),mean_label_changed=('label_changed','mean'),mean_original_positive_changed=('positive_moved_to_negative','mean'),mean_positive_cross_patient=('new_positive_other_patient','mean'));s.to_csv(a.out/'U2_movement_summary.csv');print(s.to_string())
if __name__=='__main__':main()

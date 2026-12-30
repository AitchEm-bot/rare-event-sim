"""Calendar NCV comparator, same patient-Brier estimand as LR validation feasibility pilot."""
from bj_validation_pilot import *
from restest.methods import Calendar
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--resume',action='store_true');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 files=list(sorted((ROOT/'src/restest').glob('*.py')))+[Path(__file__).resolve(),ROOT/'scripts/bj_validation_pilot.py',ROOT/'configs/base.yaml']
 spec={'R':R,'reps':10,'sha256':{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}};s=a.out/'run_spec.json'
 if s.exists():assert a.resume and json.loads(s.read_text())==spec
 else:s.write_text(json.dumps(spec,indent=2))
 for k in [5,10,20,40]:
  cfg=C.scenario_config(dict(name=f'bj_validation_K{k}',block='core',horizons=[30],n_sim=10,overrides={'cohort':{'n_events':k}}));t=test_bundle(cfg,a.out/'cache')
  for rep in range(1,11):
   file=a.out/'raw'/f'K{k}'/f'rep_{rep:04d}.parquet'
   if file.exists():continue
   start=time.monotonic();d=make_bundle(dev_cohort(cfg,rep),cfg);m=Calendar()
   st=fit(m,d,np.ones(d.cohort.n,bool),rng(k,rep,2))
   row=dict(K=k,rep=rep,method='calendar',**ncv(m,d,t,k,rep,st));write_atomic(pd.DataFrame([row]),file)
   print(k,rep,round(time.monotonic()-start,1),flush=True)
 return 0
if __name__=='__main__':raise SystemExit(main())

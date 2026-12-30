"""Extend core feasibility replicates from 5 to 10 per K, with frozen identical method settings."""
from bj_validation_pilot import *
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--prior',type=Path,required=True);p.add_argument('--resume',action='store_true');a=p.parse_args()
 a.out.mkdir(parents=True,exist_ok=True)
 prior=json.loads((a.prior/'run_spec.json').read_text())
 assert prior['B']==B and prior['R']==R and prior['reps']==REPS and not prior['smoke']
 for f,v in prior['sha256'].items():assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==v
 spec={'B':B,'R':R,'first_rep':6,'last_rep':10,'prior_spec_sha256':hashlib.sha256((a.prior/'run_spec.json').read_bytes()).hexdigest(),'sha256':dict(prior['sha256'],**{str(Path(__file__).resolve().relative_to(ROOT)):hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})}
 file=a.out/'run_spec.json'
 if file.exists():assert a.resume and json.loads(file.read_text())==spec
 else:file.write_text(json.dumps(spec,indent=2))
 failed=0
 for k in [5,10,20,40]:
  cfg=C.scenario_config(dict(name=f'bj_validation_K{k}',block='core',horizons=[30],n_sim=REPS,overrides={'cohort':{'n_events':k}}));t=test_bundle(cfg,a.prior/'cache')
  for rep in range(6,11):
   f=a.out/'raw'/f'K{k}'/f'rep_{rep:04d}.parquet'
   if f.exists():continue
   start=time.monotonic()
   try:write_atomic(run(k,rep,cfg,t),f);print(k,rep,round(time.monotonic()-start,1),flush=True)
   except Exception:traceback.print_exc();failed+=1
 return bool(failed)
if __name__=='__main__':raise SystemExit(main())

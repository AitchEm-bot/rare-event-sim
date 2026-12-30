"""Pilot added label-free monitors against original CUSUM and RCV."""
from pathlib import Path
import argparse,sys,time,hashlib,json
import numpy as np,pandas as pd,joblib
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from restest import config as C,data as D,cusum as CS
from restest.runner import write_atomic
from bj_new_monitors import scores
from bj_e8_monitor import eligibility,alarms,calibrate,burden,evaluate,ceiling

def configs():
 out=[]
 for fam,ks,o in [('core',[5,10,20,40],{}),('null',[5,20,40],{'events':{'subclinical_fraction':1.}}),('ar',[5,20,40],{'measurement':{'ar_fraction':.5}}),('drift',[5,20,40],{'patients':{'drift_sd_per_year':.15}})]:
  for k in ks:out.append(C.scenario_config(dict(name=f'bj_monitor_{fam}_K{k}',block=fam,n_sim=10,horizons=[30],overrides={'cohort':{'n_events':k},**o})))
 return out

def all_scores(c,sigma,nb,k):
 s=scores(c,sigma,nb,k);v=CS.run(c,sigma,k,None,nb).s.copy();v[c.d_pos<nb]=np.nan;s['cusum']=v;s['rcv']=CS.rcv_scores(c,nb);return s

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--resume',action='store_true');a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);cfgs=configs();files=sorted((ROOT/'src/restest').glob('*.py'))+[Path(__file__).resolve(),ROOT/'scripts/bj_new_monitors.py',ROOT/'scripts/bj_e8_monitor.py'];spec={'configs':cfgs,'replicates':10,'source_sha256':{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}};meta=out/'run_spec.json'
 if any(out.iterdir()):assert a.resume and json.loads(meta.read_text())==spec
 else:meta.write_text(json.dumps(spec,indent=2))
 (out/'cache').mkdir(exist_ok=True);start=time.perf_counter();n=0
 for cfg in cfgs:
  name=cfg['scenario']['name'];cache=out/'cache'/f'{name}.joblib';pending=[i for i in range(1,11) if not (out/'raw'/name/f'rep_{i:04d}.parquet').exists()]
  if not pending:continue
  if cache.exists():test=joblib.load(cache)
  else:test=D.test_cohort(cfg);tmp=cache.with_suffix('.tmp');joblib.dump(test,tmp);tmp.replace(cache)
  nb=cfg['analysis']['baseline_draws'];k=cfg['analysis']['cusum_k'];ora=ceiling(test,cfg['measurement']['sigma_w'])
  for rep in pending:
   dev=D.dev_cohort(cfg,rep);sigma=CS.sigma_hat(dev);sd=all_scores(dev,sigma,nb,k);st=all_scores(test,sigma,nb,k);rows=[];_,ok,expo=eligibility(test,30,nb);_,dok,dexpo=eligibility(dev,30,nb)
   for method in sd:
    for mode in ['run','each','refractory30']:
     th=calibrate(dev,sd[method],30,nb,mode,.5);al=alarms(test,st[method],th,ok);db=burden(dev,alarms(dev,sd[method],th,dok),dexpo,mode)
     for window in ['study','true']:
      vals,_=evaluate(test,al,30,nb,mode,cfg,window,ora);rows.append(dict(scenario=name,rep=rep,K=cfg['cohort']['n_events'],family=cfg['scenario']['block'],method=method,episode_rule=mode,window=window,threshold=th,dev_burden=db,**vals))
   d=pd.DataFrame(rows);assert len(d)==30 and not d.duplicated(['method','episode_rule','window']).any();write_atomic(d,out/'raw'/name/f'rep_{rep:04d}.parquet');n+=1
   if n%5==0:print(f'{n} new / 130 target; {name} rep={rep}; elapsed={time.perf_counter()-start:.1f}s',flush=True)
 print(f'Completed new {n} reps; elapsed={time.perf_counter()-start:.1f}s',flush=True)
if __name__=='__main__':main()

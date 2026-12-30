"""E1/E2/E8 10-replicate pilot, isolated extension engine. No held-out shift."""
from pathlib import Path
import sys,time,traceback,json,hashlib,argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from restest import config as C
from restest.grid import _test_for,_single_thread_env,_init_worker
from restest.runner import write_atomic,run_replicate
from bj_e8_monitor import run_monitor

def configs():
 v=[('base',{}),('reactive',{'schedule':{'frequency':'sparse','retest':{'enabled':True}},'events':{'diagnosis':'triggered'}}),('sparse_triggered',{'schedule':{'frequency':'sparse'},'events':{'diagnosis':'triggered'}}),('weak',{'events':{'rise_median':.15}}),('short',{'events':{'prodrome_median_days':7.}}),('noisy',{'measurement':{'ar_fraction':.5,'t_df':3},'patients':{'drift_sd_per_year':.15}})]
 return [C.scenario_config(dict(name=f'bj_{family}_K{k}',block=family,horizons=[30],n_sim=10,overrides={'cohort':{'n_events':k},**changes})) for family,changes in v for k in [5,10,20,40]]

def diagnostic(c):
 ev=c.event;dep=c.event_day;dp=c.d_pat;dd=c.d_day;delta=dep[dp]-dd
 cur=ev[dp]&(delta>=1)&(delta<=30);prev=ev[dp]&(delta>=31)&(delta<=60)
 # All observable calendar days on/after day 30, leading up to diagnosis.
 ncur=np.clip(dep[ev]-30,0,30).sum();nprev=np.clip(dep[ev]-60,0,30).sum()
 rcur=cur.sum()/ncur if ncur else np.nan;rprev=prev.sum()/nprev if nprev else np.nan
 return dict(n_events=int(ev.sum()),median_diagnosis_lag=float(np.median(c.prodrome_len[ev])),near_draws=int(cur.sum()),prior_draws=int(prev.sum()),near_persondays=int(ncur),prior_persondays=int(nprev),near_density=rcur,prior_density=rprev,density_ratio=rcur/rprev if rprev>0 else np.nan,n_retests=int(c.d_retest.sum()),n_triggered=int(c.meta['n_triggered']),n_protocol=int(c.meta['n_protocol']))

def job(cfg,rep,out):
 name=cfg['scenario']['name'];t=time.perf_counter()
 try:
  test=_test_for(cfg,out/'cache');keep={};d=run_replicate(cfg,rep,test,keep=keep);dev=keep['_dev'];assert len(d)>0 and dev.cohort.n_events==cfg['cohort']['n_events']
  mon,events=run_monitor(dev,test,keep,cfg,sweep=cfg['scenario']['block']=='base');tag=dict(scenario=name,rep=rep,family=cfg['scenario']['block'],K=cfg['cohort']['n_events'])
  for v,p in [(mon.assign(**tag),out/'monitor'/name/f'rep_{rep:04d}.parquet'),(pd.DataFrame([{**tag,**diagnostic(dev.cohort)}]),out/'diagnostics'/name/f'rep_{rep:04d}.parquet')]:write_atomic(v,p)
  if events is not None:write_atomic(events.assign(**tag),out/'events'/name/f'rep_{rep:04d}.parquet')
  write_atomic(d,out/'raw'/name/f'rep_{rep:04d}.parquet');test.extra.pop('cusum_cache',None)
  return name,rep,time.perf_counter()-t,None
 except Exception:return name,rep,time.perf_counter()-t,traceback.format_exc()

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=3);p.add_argument('--resume',action='store_true');a=p.parse_args();assert 1<=a.workers<=3
 cfg=configs();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True);sources=sorted((ROOT/'src/restest').glob('*.py'))+[Path(__file__).resolve(),ROOT/'scripts/bj_e8_monitor.py'];spec={'configs':cfg,'replicates':10,'source_sha256':{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sources}};meta=out/'run_spec.json'
 if any(out.iterdir()):assert a.resume and json.loads(meta.read_text())==spec
 else:meta.write_text(json.dumps(spec,indent=2))
 def done(c,r):
  name=c['scenario']['name'];types=['raw','monitor','diagnostics']+(['events'] if c['scenario']['block']=='base' else []);return all((out/t/name/f'rep_{r:04d}.parquet').is_file() for t in types)
 jobs=[(c,r) for c in cfg for r in range(1,11) if not done(c,r)];print(f'Pending {len(jobs)}/240 pilot replicates (24 scenarios).',flush=True);_single_thread_env();start=time.perf_counter();failed=0
 with ProcessPoolExecutor(max_workers=a.workers,initializer=_init_worker) as pool:
  for i,f in enumerate(as_completed([pool.submit(job,c,r,out) for c,r in jobs]),1):
   name,rep,sec,err=f.result();failed+=bool(err)
   if i%5==0 or err or i==len(jobs):print(f'{i}/{len(jobs)} {name} rep {rep}: {sec:.1f}s failures={failed} elapsed={time.perf_counter()-start:.1f}',flush=True)
   if err:print(err,flush=True)
 print(f'Elapsed {time.perf_counter()-start:.1f}s failures={failed}',flush=True);return int(failed>0)
if __name__=='__main__':raise SystemExit(main())

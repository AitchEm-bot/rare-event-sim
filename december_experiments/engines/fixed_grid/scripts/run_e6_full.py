"""Approved continuation: retain verified E6 pilot, add reps 51–250, isolated output."""
from pathlib import Path
import argparse,hashlib,json,shutil,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from run_e6 import ROOT,configs,verify_e5,job,_single_thread_env,_init_worker,test_bundle
from report_e6 import read_grid

def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def signature(pilot,cfgs):
    ps=json.loads((pilot/'run_spec.json').read_text())
    assert ps['replicates']==50 and ps['configs']==cfgs
    assert all(sha(ROOT/f)==v for f,v in ps['source_sha256'].items()),'Pilot engine differs'
    return {'replicates':250,'pilot_replicates':50,'configs':cfgs,'pilot_spec_sha256':sha(pilot/'run_spec.json'),'source_sha256':{**ps['source_sha256'],str(Path(__file__).resolve().relative_to(ROOT)):sha(Path(__file__))}}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--e5',type=Path,required=True);p.add_argument('--pilot',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--approved-full',action='store_true',required=True);p.add_argument('--resume',action='store_true');a=p.parse_args()
    if not 1<=a.workers<=4:p.error('Workers must be 1–4')
    pilot=a.pilot.resolve();out=a.out.resolve();e5=a.e5.resolve()
    if out in (pilot,e5) or out.is_relative_to(pilot) or out.is_relative_to(e5) or pilot.is_relative_to(out) or e5.is_relative_to(out):p.error('Output must be isolated from E5 and pilot')
    verify_e5(e5);assert (pilot.parent/'e6_pilot.exit').read_text().strip()=='0';assert (pilot/'tables'/'decision_rates.csv').is_file()
    cfgs=configs();s=signature(pilot,cfgs);d=read_grid(pilot,cfgs,50);assert len(d)==8400 and d.interval_defined.all()
    out.mkdir(parents=True,exist_ok=True);meta=out/'run_spec.json'
    if any(out.iterdir()):
        if not a.resume or not meta.is_file() or json.loads(meta.read_text())!=s:p.error('Resume requires matching frozen run spec')
    else:meta.write_text(json.dumps(s,indent=2))
    for f in sorted((pilot/'raw').glob('*/rep_*.parquet')):
        target=out/f.relative_to(pilot);target.parent.mkdir(parents=True,exist_ok=True)
        if not target.exists():
            tmp=target.with_suffix('.tmp');shutil.copyfile(f,tmp);tmp.replace(target)
        assert sha(target)==sha(f),f'Pilot replicate differs: {target}'
    (out/'cache').mkdir(exist_ok=True)
    for c in cfgs:
        name=c['scenario']['name'];f=pilot/'cache'/f'{name}_test.joblib';target=out/'cache'/f.name
        if f.exists():
            if not target.exists():
                tmp=target.with_suffix('.tmp');shutil.copyfile(f,tmp);tmp.replace(target)
            assert sha(target)==sha(f),'Pilot reference cache differs'
        else:test_bundle(c,out/'cache')
    existing=list((out/'raw').glob('*/rep_*.parquet'));allowed={(c['scenario']['name'],i) for c in cfgs for i in range(1,251)}
    assert all((f.parent.name,int(f.stem.split('_')[-1])) in allowed for f in existing)
    jobs=[(c,r) for c in cfgs for r in range(51,251) if not (out/'raw'/c['scenario']['name']/f'rep_{r:04d}.parquet').exists()]
    print(f'Pilot copies verified: 300. Remaining new jobs: {len(jobs)}/1200. Total target: 1500.',flush=True)
    _single_thread_env();start=time.perf_counter();failed=0
    with ProcessPoolExecutor(max_workers=a.workers,initializer=_init_worker) as pool:
        for i,f in enumerate(as_completed([pool.submit(job,c,r,out) for c,r in jobs]),1):
            name,rep,sec,err=f.result();failed+=bool(err)
            if i%10==0 or err or i==len(jobs):print(f'{i}/{len(jobs)} {name} rep {rep}: {sec:.1f}s failures={failed} elapsed={time.perf_counter()-start:.1f}s',flush=True)
            if err:print(err,flush=True)
    if failed==0:
        z=read_grid(out,cfgs,250);assert len(z)==42000
        for f in (pilot/'raw').glob('*/rep_*.parquet'):assert sha(f)==sha(out/f.relative_to(pilot))
    print(f'Elapsed {time.perf_counter()-start:.1f}s; failures={failed}',flush=True)
    return int(failed>0)
if __name__=='__main__':raise SystemExit(main())

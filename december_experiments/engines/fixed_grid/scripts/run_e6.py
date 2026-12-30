"""E6 fixed-prevalence extension pilot, running the unchanged approved E5 engine.

E5 must be complete and its full report must exist before this runner may start.
New scenario names and isolated output directory protect previous outputs.
"""
from pathlib import Path
import argparse,sys,time,traceback,json,hashlib
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from restest import config as C
from restest.grid import _init_worker,_single_thread_env,_test_for
from restest.runner import write_atomic
from restest.data import test_bundle
from restest.e5_full import run_full

def configs():
    out=[]
    for null in (False,True):
        for k in (40,80,160):
            n=10*k
            name=f"e6_{'null' if null else 'core'}_N{n}_K{k}"
            overrides={"cohort":{"n_patients":n,"n_events":k}}
            if null: overrides["events"]={"subclinical_fraction":1.0}
            out.append(C.scenario_config(dict(name=name,block="e6_fixed10_null" if null else "e6_fixed10_core",
                                              n_sim=50,horizons=[30],overrides=overrides)))
    return out

def verify_e5(e5):
    e5=Path(e5)
    exitfile=e5.parent/"e5_full.exit"
    if not exitfile.is_file() or exitfile.read_text().strip()!="0":
        raise ValueError("E5 successful exit not recorded")
    from run_e5 import NAMES
    expected={(name,i) for name in NAMES for i in range(1,501)}
    files=list((e5/"raw").glob("*/rep_*.parquet"))
    actual={(f.parent.name,int(f.stem.split("_")[-1])) for f in files}
    if actual!=expected or len(files)!=3500:
        raise ValueError("E5 does not contain exactly 3,500 expected replicate files")
    if not (e5/"tables"/"summary.csv").is_file():
        raise ValueError("E5 full report not generated and verified yet")

def job(cfg,rep,out):
    t=time.perf_counter();name=cfg["scenario"]["name"]
    try:
        r=run_full(cfg,rep,_test_for(cfg,out/"cache"))
        assert len(r)==28 and not r.duplicated(["pair","strategy","rule","window","protocol"]).any()
        write_atomic(r,out/"raw"/name/f"rep_{rep:04d}.parquet")
        return name,rep,time.perf_counter()-t,None
    except Exception:return name,rep,time.perf_counter()-t,traceback.format_exc()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--e5",type=Path,required=True)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--approved-pilot",action="store_true",required=True)
    p.add_argument("--resume",action="store_true")
    args=p.parse_args()
    if args.workers<1 or args.workers>4:p.error("Pilot workers must be between 1 and 4; memory increases at large N.")
    try:verify_e5(args.e5)
    except ValueError as e:p.error(str(e))
    out=args.out.resolve();cfgs=configs()
    sources=list((ROOT/"src"/"restest").glob("*.py"))+[Path(__file__)]
    signature={"replicates":50,"configs":cfgs,"source_sha256":{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(sources)}}
    out.mkdir(parents=True,exist_ok=True)
    meta=out/"run_spec.json"
    if any(out.iterdir()):
        if not args.resume or not meta.is_file() or json.loads(meta.read_text())!=signature:
            p.error("Existing output requires matching signature and --resume")
    else:meta.write_text(json.dumps(signature,indent=2))
    _single_thread_env()
    for cfg in cfgs:test_bundle(cfg,out/"cache")
    jobs=[(c,r) for c in cfgs for r in range(1,51) if not (out/"raw"/c["scenario"]["name"]/f"rep_{r:04d}.parquet").exists()]
    start=time.perf_counter();failed=0
    print(f"Remaining {len(jobs)} / 300 E6 pilot replicates",flush=True)
    with ProcessPoolExecutor(max_workers=args.workers,initializer=_init_worker) as pool:
        for i,f in enumerate(as_completed([pool.submit(job,c,r,out) for c,r in jobs]),1):
            name,rep,sec,err=f.result();failed+=bool(err)
            if i%5==0 or err or i==len(jobs):print(f"{i}/{len(jobs)} {name} rep {rep}: {sec:.1f}s, failures={failed}, elapsed={time.perf_counter()-start:.1f}s",flush=True)
            if err:print(err,flush=True)
    print(f"Elapsed {time.perf_counter()-start:.1f}s; failures={failed}",flush=True)
    return int(failed>0)
if __name__=="__main__":raise SystemExit(main())

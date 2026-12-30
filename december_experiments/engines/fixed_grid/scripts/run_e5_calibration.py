"""Run E5 calibration sensitivity pilot in a separate output directory."""
from pathlib import Path
import argparse, sys, time, traceback, json
from concurrent.futures import ProcessPoolExecutor, as_completed
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from restest import config as C
from restest.grid import _init_worker, _single_thread_env, _test_for
from restest.runner import write_atomic
from restest.e5_calibration import run_calibration

NAMES=("core_K5","core_K10","core_K20","core_K40","nullsignal_K5","nullsignal_K20","nullsignal_K40")
def configs():
    sc={s["name"]:s for s in C.load_grid()}
    for s in C.load_grid(ROOT/"configs"/"grid_review.yaml"):
        sc.setdefault(s["name"],s)
    return [C.scenario_config({**sc[name],"horizons":[30]}) for name in NAMES]

def job(cfg,rep,out):
    t=time.perf_counter(); name=cfg["scenario"]["name"]
    try:
        r=run_calibration(cfg,rep,_test_for(cfg,out/"cache"))
        write_atomic(r,out/"raw"/name/f"rep_{rep:04d}.parquet")
        return name,rep,time.perf_counter()-t,None
    except Exception: return name,rep,time.perf_counter()-t,traceback.format_exc()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--workers",type=int,default=6)
    p.add_argument("--reps",type=int,default=20);p.add_argument("--only",choices=NAMES,nargs="+")
    args=p.parse_args();out=args.out.resolve()
    if not 1<=args.reps<=20: p.error("Pilot runner only: 1–20 replicates per scenario.")
    if args.workers<1: p.error("workers must be positive")
    if out.exists() and any(out.iterdir()): p.error("Use a fresh output directory")
    cfgs=[c for c in configs() if not args.only or c["scenario"]["name"] in args.only]
    out.mkdir(parents=True,exist_ok=True)
    (out/"config.json").write_text(json.dumps(cfgs,indent=2))
    _single_thread_env()
    # Generate caches serially before parallel workers (avoids concurrent writers).
    from restest.data import test_bundle
    for cfg in cfgs: test_bundle(cfg,out/"cache")
    t=time.perf_counter();failed=0
    with ProcessPoolExecutor(max_workers=args.workers,initializer=_init_worker) as pool:
        fs=[pool.submit(job,c,r,out) for c in cfgs for r in range(1,args.reps+1)]
        for i,f in enumerate(as_completed(fs),1):
            n,r,sec,err=f.result();failed+=bool(err)
            line=f"{i}/{len(fs)} {n} rep {r}: {sec:.1f}s, failures={failed}"
            print(line,flush=True)
            if err: print(err,flush=True)
    print(f"Total elapsed {time.perf_counter()-t:.1f}s; failures={failed}",flush=True)
    return int(failed>0)
if __name__=="__main__": raise SystemExit(main())

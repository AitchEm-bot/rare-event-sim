"""Author-approved E5 500-replicate run, resumable, fresh isolated output."""
from pathlib import Path
import argparse,sys,time,traceback,json,hashlib
from concurrent.futures import ProcessPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from restest.grid import _init_worker,_single_thread_env,_test_for
from restest.runner import write_atomic
from restest.e5_full import run_full
from run_e5 import configs
from restest.data import test_bundle

def job(cfg,rep,out):
    t=time.perf_counter(); name=cfg["scenario"]["name"]
    try:
        d=run_full(cfg,rep,_test_for(cfg,out/"cache"))
        assert len(d)==28 and not d.duplicated(["pair","strategy","rule","window","protocol"]).any()
        write_atomic(d,out/"raw"/name/f"rep_{rep:04d}.parquet")
        return name,rep,time.perf_counter()-t,None
    except Exception:return name,rep,time.perf_counter()-t,traceback.format_exc()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--workers",type=int,default=8)
    p.add_argument("--approved-500",action="store_true",required=True);p.add_argument("--resume",action="store_true")
    a=p.parse_args();out=a.out.resolve();cfgs=configs()
    if a.workers<1:p.error("workers must be positive")
    sources=list((ROOT/"src"/"restest").glob("*.py"))+[Path(__file__),ROOT/"scripts"/"run_e5.py"]
    signature={"replicates":500,"configs":cfgs,"source_sha256":{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(sources)}}
    out.mkdir(parents=True,exist_ok=True)
    meta=out/"run_spec.json"
    if any(out.iterdir()):
        if not a.resume or not meta.exists() or json.loads(meta.read_text())!=signature:p.error("Existing output requires matching signature and --resume")
    else:meta.write_text(json.dumps(signature,indent=2))
    _single_thread_env()
    for cfg in cfgs:test_bundle(cfg,out/"cache")
    jobs=[(c,r) for c in cfgs for r in range(1,501) if not (out/"raw"/c["scenario"]["name"]/f"rep_{r:04d}.parquet").exists()]
    t=time.perf_counter(); failed=0
    print(f"Remaining {len(jobs)} / 3500",flush=True)
    with ProcessPoolExecutor(max_workers=a.workers,initializer=_init_worker) as pool:
        fs=[pool.submit(job,c,r,out) for c,r in jobs]
        for i,f in enumerate(as_completed(fs),1):
            n,r,sec,err=f.result();failed+=bool(err)
            if i%25==0 or err or i==len(fs):
                print(f"{i}/{len(fs)} {n} rep {r}: {sec:.1f}s, failures={failed}, elapsed={time.perf_counter()-t:.1f}s",flush=True)
            if err:print(err,flush=True)
    print(f"Elapsed {time.perf_counter()-t:.1f}s; failures={failed}",flush=True)
    return int(failed>0)
if __name__=="__main__":raise SystemExit(main())

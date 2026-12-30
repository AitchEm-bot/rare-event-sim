"""Step 1. Collect the raw replicate records per scenario.  Run from the repository root:
    python 1_load_raw.py OUT        (about 20 s; writes OUT/sel/*.parquet)
"""
import pandas as pd, pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, sys, time, glob, os
from concurrent.futures import ProcessPoolExecutor
S=sys.argv[1]; os.makedirs(S+'/sel',exist_ok=True); M=['auroc','auprc','slope','auroc_ts','prevalence','sens','fa_py','lead','burden_py','alarm_draws_py','lead0_mean']
def one(a):
    run,sc=a; out=f'{S}/sel/{run}__{sc}.parquet'
    if os.path.exists(out): return 0
    ts=[]
    for f in glob.glob(f'results/{run}/raw/{sc}/*.parquet'):
        t=pq.ParquetFile(f).read(); 
        if run!='harmonised': t=t.filter(pc.is_in(t['metric'],value_set=pa.array(M)))
        ts.append(t)
    d=pa.concat_tables(ts,promote_options='permissive'); pq.write_table(d,out+'.tmp'); os.replace(out+'.tmp',out); return len(d)
if __name__=='__main__':
    t=time.time(); jobs=[(r,s) for r in ('full','review','harmonised') for s in os.listdir(f'results/{r}/raw')]
    with ProcessPoolExecutor(10) as ex: n=sum(ex.map(one,jobs))
    print(len(jobs),n,round(time.time()-t),'s',flush=True)

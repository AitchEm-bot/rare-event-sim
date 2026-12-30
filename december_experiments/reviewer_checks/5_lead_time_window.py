"""Step 5. Share of events with a usable draw before diagnosis.
Run from the repository root:  python 5_lead_time_window.py
"""
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,'src')
import numpy as np
from pathlib import Path
from restest import config as C
from restest.data import test_bundle
for k in (5,10,20,40):
    cfg=C.scenario_config([s for s in C.load_grid() if s['name']==f'core_K{k}'][0]); c=test_bundle(cfg,Path('results/full/cache')).cohort
    ev=np.flatnonzero(c.event); w=c.weight; row=[]
    for thr in (.07,.14):
        on=c.event_day-c.prodrome_len; tot=np.log1p(c.rise); cross=np.where(tot>=thr,on+c.prodrome_len*thr/np.maximum(tot,1e-9),np.inf)
        first=np.full(c.n,np.inf); ok=c.event[c.d_pat]&(c.d_day>=cross[c.d_pat])&(c.d_day<=c.event_day[c.d_pat]-1); np.minimum.at(first,c.d_pat[ok],c.d_day[ok].astype(float))
        has=np.isfinite(first[ev]); lead=(c.event_day-first)[ev][has]; row.append(f'rise>={thr}: draw available {has.mean():.3f}, mean days left {lead.mean():.2f}, never reaches {(tot[ev]<thr).mean():.3f}')
    anyp=np.zeros(c.n,bool); q=c.event[c.d_pat]&(c.d_day>=(c.event_day-c.prodrome_len)[c.d_pat])&(c.d_day<=c.event_day[c.d_pat]-1); anyp[c.d_pat[q]]=True
    print(k,len(ev),row,'any draw in prodrome',round(anyp[ev].mean(),3))

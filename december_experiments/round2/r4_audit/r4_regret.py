"""Recompute R4 regret comparisons from frozen E5 data; no model fits."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
PROPS = ['scenario','pair','strategy','rule','window','metric','protocol']

def stats(x):
    return pd.Series({'mean':float(x.mean()),'mcse':float(x.std(ddof=1)/np.sqrt(len(x)))})
def summarise(data):
    rows=[]
    for reference_name, df in [('reference',data), ('reference_split',data[data.strategy=='split'])]:
        total_counts=df.groupby(PROPS,dropna=False).size()
        d=df.copy()
        d=d.loc[np.isfinite(d[reference_name]) & np.isfinite(d.estimate)]
        ref=d[reference_name]
        d['default']=np.maximum(ref,0.)
        a=d.pick_complex.astype(bool)
        b=d.point_pick_complex.astype(bool)
        d['interval']=d.default-np.where(a,ref,0.)
        d['point']=d.default-np.where(b,ref,0.)
        if reference_name=='reference':
            np.testing.assert_allclose(d.interval,d.regret,rtol=1e-10,atol=1e-12)
            np.testing.assert_allclose(d.point,d.point_regret,rtol=1e-10,atol=1e-12)
        d['interval_minus_point']=d.interval-d.point
        d['default_minus_point']=d.default-d.point
        d['interval_minus_default']=d.interval-d.default
        d['ref_positive']=(ref>0).astype(float)
        d['reference_gap']=ref
        for key,g in d.groupby(PROPS,dropna=False,sort=True):
            row=dict(zip(PROPS,key)); row['reference_target']=reference_name
            row['n']=len(g); row['n_excluded']=int(total_counts.loc[key]-len(g))
            for name in ['default','interval','point','interval_minus_point','default_minus_point','interval_minus_default','ref_positive','reference_gap']:
                s=stats(g[name]);row.update({name+'_mean':s['mean'],name+'_mcse':s['mcse']})
            rows.append(row)
    return pd.DataFrame(rows)
def run(inp,out):
    data=pd.read_csv(inp,keep_default_na=False,na_values=[''])
    assert len(data)==98000 and data[['scenario','rep']+PROPS[1:]].duplicated().sum()==0
    assert set(data['scenario'].value_counts())=={14000}
    res=summarise(data)
    out.mkdir(parents=True,exist_ok=True)
    res.to_csv(out/'r4_all_regret.csv',index=False)
    r=res[(res.strategy=='cv') & (res.metric=='auroc') &(res.reference_target=='reference') & res.scenario.str.startswith('core')]
    r.to_csv(out/'r4_core_cv_auroc.csv',index=False)
    print(r[['scenario','pair','n','point_mean','interval_mean','default_mean','interval_minus_point_mean','interval_minus_point_mcse','default_minus_point_mean','default_minus_point_mcse','interval_minus_default_mean','interval_minus_default_mcse','ref_positive_mean']].to_string(index=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('input',type=Path)
    ap.add_argument('output',type=Path)
    a=ap.parse_args();run(a.input,a.output)

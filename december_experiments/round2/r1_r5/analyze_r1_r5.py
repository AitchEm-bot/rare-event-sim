"""Post hoc R1/R5 descriptive audit of frozen December outputs; no simulation fitting.

Usage: python analyze_r1_r5.py --overlay /path/to/overlay --out /empty/output
Requires pandas, numpy, pyarrow. Read-only use of archive; output goes elsewhere.
"""
import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import math

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--overlay', type=Path, required=True)
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
ROOT = a.overlay.resolve()
OUT = a.out.resolve()
OUT.mkdir(parents=True, exist_ok=True)
D = ROOT/'december_experiments'
assert OUT != ROOT and ROOT not in OUT.parents, 'output must not alter the frozen overlay'
engine = D/'engines/paired'

source_checks=[]
for run,num in [('e5_full',3500),('e6_full',1500)]:
    spec=json.loads((D/'results'/run/'run_spec.json').read_text())
    for path,h in spec['source_sha256'].items():
        actual=hashlib.sha256((engine/path).read_bytes()).hexdigest()
        source_checks.append(dict(run=run,path=path,expected_sha256=h,observed_sha256=actual,matches=actual==h))
    raw=sorted((D/'results'/run/'raw').rglob('rep_*.parquet'))
    assert len(raw)==num, (run,len(raw))
pd.DataFrame(source_checks).to_csv(OUT/'source_hash_checks.csv',index=False)
assert all(x['matches'] for x in source_checks)

cols=['scenario','rep','estimate','ci_lo','ci_hi','reference','reference_split','interval_defined','pair','strategy','rule','window','metric','protocol','n_eval_events','n_defined','test_burden_a','test_burden_b','split_test_burden_a','split_test_burden_b','independent_detector_sensitivity','independent_cusum_sensitivity','split_detector_sensitivity','split_cusum_sensitivity']
runs=[]
for run,num,reps in [('e5_full',3500,500),('e6_full',1500,250)]:
    fs=sorted((D/'results'/run/'raw').rglob('rep_*.parquet'))
    t=ds.dataset([str(x) for x in fs],format='parquet').to_table(columns=cols).to_pandas()
    assert len(t)==num*28
    assert not t.duplicated(['scenario','rep','pair','strategy','rule','window','protocol']).any()
    counts=t.groupby('scenario')['rep'].nunique()
    assert counts.eq(reps).all()
    t['K']=t.scenario.str.extract(r'_K(\d+)$').astype(int)
    t['N']=t.scenario.str.extract(r'_N(\d+)_').fillna('200').astype(int)
    t['signal']=~t.scenario.str.contains('null')
    t['run']=run
    t['ci_numeric']=np.isfinite(t.ci_lo)&np.isfinite(t.ci_hi)
    assert (t.interval_defined.astype(bool)==t.ci_numeric).all()
    runs.append(t)
table=pd.concat(runs,ignore_index=True)
keys=['run','scenario','N','K','signal','pair','strategy','rule','window','metric','protocol']
rows=[]
for k,g in table.groupby(keys,dropna=False):
    row=dict(zip(keys,k))
    for target in (['reference','reference_split'] if row['strategy']=='split' else ['reference']):
        ref=g[target]
        present=np.isfinite(ref)
        ci=g.ci_numeric
        valid=present&ci
        covered=(g.ci_lo<=ref)&(ref<=g.ci_hi)&valid
        n=len(g); nr=int(present.sum()); nv=int(valid.sum()); hits=int(covered.sum())
        cov_cond=hits/nv if nv else np.nan
        cov_uncond=hits/nr if nr else np.nan
        z=(g.ci_lo==g.ci_hi)&ci
        rows.append(dict(**row,reference_target=target,n_reps=n,n_reference=nr,n_interval=int(ci.sum()),
            coverage_conditional_n=nv,coverage_hits=hits,coverage_conditional=cov_cond,
            coverage_conditional_mcse=math.sqrt(cov_cond*(1-cov_cond)/nv) if nv else np.nan,
            coverage_unconditional=cov_uncond,coverage_unconditional_mcse=math.sqrt(cov_uncond*(1-cov_uncond)/nr) if nr else np.nan,
            zero_width_intervals=int(z.sum()),zero_width_rate=z.sum()/ci.sum() if ci.sum() else np.nan,
            mean_ci_width=(g.ci_hi-g.ci_lo).mean(),median_ci_width=(g.ci_hi-g.ci_lo).median(),
            eval_events_min=g.n_eval_events.min(),eval_events_max=g.n_eval_events.max(),
            estimate_mean=g.estimate.mean(),reference_mean=ref.mean(),paired_bias_mean=(g.estimate-ref).mean(),
            paired_bias_mcse=(g.estimate-ref).sem(),n_bootstrap_defined_min=g.n_defined.min(),n_bootstrap_defined_max=g.n_defined.max()))
cov=pd.DataFrame(rows).sort_values(keys+['reference_target'])
cov.to_csv(OUT/'r5_coverage_all.csv',index=False)

# Main coverage display with same alarm and detection convention as the revised native study-window table.
maincov=cov[(cov.metric=='sensitivity')&(cov.rule=='native')&(cov.window=='study')&(cov.protocol=='oof')]
maincov.to_csv(OUT/'r5_coverage_native_oof_study.csv',index=False)

# Audit the 9% headline explicitly under originally quoted rule and native rule.
sel=cov[(cov.run=='e5_full')&(cov.scenario=='nullsignal_K5')&(cov.metric=='sensitivity')&(cov.strategy=='split')&(cov.rule.isin(['run','native']))&(cov.protocol=='oof')]
sel.to_csv(OUT/'r5_null_k5_detail.csv',index=False)
orig=sel[(sel.rule=='run')&(sel.window=='study')&(sel.reference_target=='reference')].iloc[0]
assert int(orig.coverage_hits)==45 and int(orig.zero_width_intervals)==415 and int(orig.n_reps)==500 and int(orig.eval_events_min)==int(orig.eval_events_max)==2
split=sel[(sel.rule=='run')&(sel.window=='study')&(sel.reference_target=='reference_split')].iloc[0]
assert int(split.coverage_hits)==74

# Direct paired new-model contrasts at identical reference/window; each rule uses reset-CUSUM, not non-reset.
def summarise(g):
    assert np.allclose(g.reference,g.independent_detector_sensitivity-g.independent_cusum_sensitivity,equal_nan=True)
    delta_burden=g.test_burden_a-g.test_burden_b
    return pd.Series(dict(n=len(g),detector_sensitivity=g.independent_detector_sensitivity.mean(),
        detector_sensitivity_mcse=g.independent_detector_sensitivity.sem(),cusum_sensitivity=g.independent_cusum_sensitivity.mean(),
        cusum_sensitivity_mcse=g.independent_cusum_sensitivity.sem(),sensitivity_gap=g.reference.mean(),sensitivity_gap_mcse=g.reference.sem(),
        detector_burden=g.test_burden_a.mean(),cusum_burden=g.test_burden_b.mean(),burden_gap=delta_burden.mean(),burden_gap_mcse=delta_burden.sem(),)
    )
test=table[(table.metric=='sensitivity')&(table.strategy=='cv')].copy()
stkeys=['run','scenario','N','K','signal','rule','window','protocol']
summary=pd.DataFrame([dict(zip(stkeys,k),**summarise(g).to_dict()) for k,g in test.groupby(stkeys)])
summary.to_csv(OUT/'r1_reset_detector_comparisons_all.csv',index=False)
core=summary[(summary.run=='e5_full')&(summary.signal)&(summary.window=='study')&(summary.rule.isin(['native','run']))]
core.to_csv(OUT/'r1_reset_detector_core_study.csv',index=False)
print(f'Verified {len(source_checks)} recorded source SHA-256 hashes; {len(table):,} records across 5,000 replicate output files.')
print('R5 original 9% condition:', orig[['coverage_hits','n_reps','zero_width_intervals','eval_events_min','coverage_conditional','coverage_conditional_mcse']].to_dict())
print('R5 split-fit coverage:',split[['coverage_hits','n_reps','coverage_conditional','coverage_conditional_mcse']].to_dict())
print('E5 native study core summary:\n',core[core.rule=='native'][['K','protocol','detector_sensitivity','cusum_sensitivity','sensitivity_gap','sensitivity_gap_mcse','detector_burden','cusum_burden','burden_gap','burden_gap_mcse']].to_string(index=False))

# Degeneracy audit: compare hits within zero-width vs nonzero-width groups (no exclusions in overall coverage).
s=table[(table.run=='e5_full')&(table.scenario=='nullsignal_K5')&(table.metric=='sensitivity')&(table.strategy=='split')&(table.rule.isin(['run','native']))&(table.protocol=='oof')&(table.window=='study')].copy()
s['zero_width']=s.ci_lo==s.ci_hi
degen=[]
for (rule,zero_width),g in s.groupby(['rule','zero_width']):
    for ref in ['reference','reference_split']:
        hit=(g.ci_lo<=g[ref])&(g[ref]<=g.ci_hi)
        degen.append(dict(rule=rule,zero_width=zero_width,reference=ref,n=len(g),hits=int(hit.sum()),coverage=hit.mean(),
                          estimates='; '.join(f'{k:g}:{v}' for k,v in sorted(g.estimate.value_counts().items()))))
pd.DataFrame(degen).to_csv(OUT/'r5_null_k5_degeneracy.csv',index=False)

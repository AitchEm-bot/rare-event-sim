"""Draft monitoring table panels from complete archive and E5 tables.
Do not join unlike windows, populations or alarm definitions."""
from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent;r=p.parent
src=r/'digital_twin_kidney-main/results/harmonised/tables/core.csv'
d=pd.read_csv(src)
d=d[(d.rule=='run')&(d.target==.5)&d.K.isin([5,10,20,40])]
assert set(d.metric)=={'burden_py','fa_py','lead','sens'}
a=d.pivot(index=['scenario','K','method','rule','target'],columns='metric',values=['mean','mcse','n'])
a.columns=['_'.join(x) for x in a.columns];a=a.reset_index()
assert len(a)==20 and not a.duplicated(['K','method']).any()
a['window']='prodrome_locked';a['reference']='archived_harmonised';a.to_csv(p/'draft_monitoring_panel_A.csv',index=False)
b=pd.read_csv(r/'phase2/e5_full/tables/burden_summary.csv')
b=b[(b.scenario.str.startswith('core_K'))&(b.strategy=='cv')&(b.rule=='run')&(b.rep_group=='all_500')].copy()
assert len(b)==8 and set(b.protocol)=={'fitted','oof'}
b['K']=b.scenario.str.split('K').str[-1].astype(int)
b['window']='study';b['reference']='full_refit';b['target']=.5
s=pd.read_csv(r/'phase2/e5_full/tables/summary.csv')
s=s[(s.scenario.str.startswith('core_K'))&(s.strategy=='cv')&(s.rule=='run')&(s.rep_group=='all_500')&(s.metric=='sensitivity')&(s.window=='study')]
z=b.merge(s[['scenario','protocol','reference','reference_mcse','estimate','estimate_mcse','coverage_conditional','coverage_conditional_mcse']],on=['scenario','protocol'],validate='one_to_one',suffixes=('','_paired'))
z=z.rename(columns={'reference_paired':'difference_detector_minus_cusum','reference_mcse':'difference_mcse'})
assert z.n.eq(500).all()
assert (z.difference_detector_minus_cusum-(z.sensitivity_detector-z.sensitivity_cusum)).abs().max()<1e-12
cols=['K','scenario','protocol','rule','window','reference','target','n','sensitivity_detector','sensitivity_detector_mcse','sensitivity_cusum','sensitivity_cusum_mcse','difference_detector_minus_cusum','difference_mcse','detector','detector_mcse','cusum','cusum_mcse','both_mean_gate','detector_in_range','cusum_in_range','estimate','estimate_mcse','coverage_conditional','coverage_conditional_mcse']
z[cols].sort_values(['K','protocol']).to_csv(p/'draft_monitoring_panel_B.csv',index=False)
print('Panel A',len(a),'rows; B',len(z),'rows; joint mean burden gate',int(z.both_mean_gate.sum()),'of',len(z))
print(z[['K','protocol','difference_detector_minus_cusum','difference_mcse','detector','cusum','both_mean_gate']].sort_values(['K','protocol']).to_string(index=False))

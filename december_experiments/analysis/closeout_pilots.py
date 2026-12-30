"""Descriptive extraction from completed, approved pilot summaries; no new fits."""
from pathlib import Path
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parent
O=R/'closeout_review'; O.mkdir(exist_ok=True)
def load(p): return pd.read_csv(R/p)
def md(df): 
    df=df.copy()
    return '| '+' | '.join(map(str,df.columns))+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(str(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
def fmt(df,cols, digits=3):
    df=df.copy()
    for c in cols: df[c]=df[c].map(lambda x:f'{x:.{digits}f}' if pd.notna(x) else 'NA')
    return df
c=load('e1_e2_e8_pilot/completion.csv')
assert len(c)==24 and c.completed.eq(10).all()
r=load('e1_e2_e8_pilot/reactivity_summary.csv')
r=r[r.family.isin(['reactive','sparse_triggered'])].sort_values(['K','family'])
assert r.density_ratio_count.eq(10).all()
r=r[['family','K','density_ratio_mean','density_ratio_mcse','median_diagnosis_lag_mean','n_retests_mean']]
r.to_csv(O/'reactivity_review.csv',index=False)
l=load('e1_e2_e8_pilot/landmark_summary.csv')
assert len(l)==144 and l.auroc_count.eq(10).all() and l.auprc_count.eq(10).all()
# Highest mean, not a confidence interval or confirmed winner. Retain paired MCSE in original summary.
w=[]
for (family,k),g in l.groupby(['family','K']):
 a=g.loc[g.auroc_mean.idxmax()]; b=g.loc[g.auprc_mean.idxmax()]
 w.append(dict(family=family,K=k,AUROC_method=a.method,AUROC_mean=a.auroc_mean,AP_method=b.method,AP_mean=b.auprc_mean,AP_winner_lift=b.lift_mean))
w=pd.DataFrame(w);w.to_csv(O/'variant_top_means.csv',index=False)
m=load('e1_e2_e8_pilot/monitor_summary.csv')
m=m[(m.episode_rule=='run')&(m.start_day==30)&(m.window=='true')]
m=m[['family','K','method','sens_mean','sens_mcse','burden_py_mean','burden_py_mcse','fa_py_mean','lead_mean','pre_onset_share_caught_mean','sens_count']]
m.to_csv(O/'variant_monitor_review.csv',index=False)
b=load('e1_e2_e8_pilot/monitor_summary.csv')
b=b[(b.family=='base')&(b.episode_rule=='run')&(b.window=='study')]
b=b[['K','method','start_day','sens_mean','sens_mcse','burden_py_mean','burden_py_mcse','lead_mean','lead_mcse','pre_onset_share_caught_mean','lead0_mean_mean','sens_count']]
b.to_csv(O/'start_sweep_review.csv',index=False)
e=load('e4/pilot/tables/summary_estimates.csv')
e=e[(e.strategy=='cv')&(e.metric=='auroc')&(e.method.isin(['calendar','lr','lgbm','hybrid']))].copy()
e['K']=e.scenario.str.extract(r'K(\d+)').astype(int)
e=e[['K','horizon','method','n','mean_est','mean_true','bias','mcse_bias']].sort_values(['K','method','horizon'])
assert len(e)==48 and e.n.eq(10).all()
e.to_csv(O/'fixed_grid_review.csv',index=False)
v=load('validation_combined/pilot_summary.csv'); v=v[v.method.isin(['lr','lgbm'])]
v=v[['K','method','auc632_error_mean','auc632_error_mcse','auc632plus_error_mean','auc632plus_error_mcse','boot_defined_mean','ncv_covered_mean','naive_covered_mean','ncv_width_mean','naive_width_mean']]
v.to_csv(O/'validation_review.csv',index=False)
p=load('validation_combined/replicate_records.csv')
assert len(p)==120 and p.groupby(['K','method']).size().eq(10).all()
# paired comparison of models already run; no new fitting.
z=p.pivot(index=['K','rep'],columns='method',values=['test_auc','test_ap','app_auc_error'])
rows=[]
for k,g in z.groupby(level='K'):
 row={'K':k,'n':len(g)}
 for metric in ['test_auc','test_ap','app_auc_error']:
  diff=g[(metric,'lgbm_expanded')]-g[(metric,'lgbm')]
  row[metric+'_difference']=diff.mean();row[metric+'_mcse']=diff.std(ddof=1)/np.sqrt(len(diff))
 rows.append(row)
z=pd.DataFrame(rows);z.to_csv(O/'expanded_grid_paired_review.csv',index=False)
lines=['# Completed pilot review — 23 December 2026','',
'Author-review evidence extract, not full-scale inference. Source CSVs remain unchanged. All calculations use only existing pilot records; no new model fits, scientific parameters, or held-out family access. This is a post hoc descriptive review.','',
'## E1: reactive follow-up','',
'The fitted pilot confirms a density ratio below one in all four reactive cells (director gate >1). Mean of replicate-specific density ratios differs from the generator-only aggregate ratio; both definitions are reported separately. Same mean median-lag statistic within each K; do not infer equality of every fitted event day from that alone (generator-only audit examined paired days).','',
md(fmt(r,['density_ratio_mean','density_ratio_mcse','median_diagnosis_lag_mean','n_retests_mean'])),'',
'## E2: variant grid','',
f'All 24 conditions contain ten replicate bundles. Highest mean reference AUROC and AP differ in {int((w.AUROC_method!=w.AP_method).sum())}/24 conditions. Top means are descriptive rankings only. The sparse-triggered control is a sixth comparative family, not an additional vote in the five-variant recommendation criterion. No final recommendations frozen and no shifted-family test.','',
md(fmt(w,['AUROC_mean','AP_mean','AP_winner_lift'],4)),'',
'See variant_monitor_review.csv for prodrome-locked monitoring at day 30 and consecutive-run episodes, including actual burden, sensitivity MCSE and conditional lead. Do not infer equal burden or ranking certainty.','',
'## E4: fixed-grid pilot','',
'40/40 completed. The fixed-calendar landmarks support identical risk sets across H within a scenario, rather than equivalence of metrics or all methods. The following LR CV AUROC contrasts are descriptive: estimate minus finite independent reference, with MCSE.','',
md(fmt(e[e.method=='lr'].drop(columns='method'),['mean_est','mean_true','bias','mcse_bias'])),'',
'## E8: start-day and lead-time pilot','',
'start_sweep_review.csv retains all four start days, five monitoring methods, and four K values, common consecutive-run episode definition and study window. It preserves conditional lead, zero-inclusive lead, share of caught events alarmed before onset, and actual burden. No causal effect or absolute ceiling; refer to all-event oracle audit separately.','',
'## Validation comparators','',
'40 completed pilot replicates (10 per K), 120 method records; calendar NCV is a separate 40-replicate pilot. .632+ errors are closer to zero than .632 in every LR and original LightGBM mean cell, but small replicate count and 30 bootstrap draws preclude a general recommendation. Nested CV is patient-average Brier only, and no coverage gain is observed for LR; mean interval widths are greater.','',
md(fmt(v,['auc632_error_mean','auc632_error_mcse','auc632plus_error_mean','auc632plus_error_mcse','boot_defined_mean','ncv_covered_mean','naive_covered_mean','ncv_width_mean','naive_width_mean'])),'',
'Paired expanded minus original LightGBM differences; MCSE across matched replicates. This is feasibility evidence, not definitive grid selection.','',
md(fmt(z,list(z.columns[2:]),4)),'',
'## Required decisions before definitive claims','',
'- Retain E1 as a documented failed reactivity gate (recommended for transparent reporting), or pre-specify and separately authorize a stronger policy. Do not turn it into a validated clinical mechanism.','- Retain E2/E4/E8 and added comparators as pilots unless the authors separately approve full scaling. No 4-of-5 eligibility or shifted-family confirmation is supported yet.','- E5 precision/burden failures remain. E6 full report required before the event-count claim.','- No real-data phase, or clinical calibration/validation. No manuscript or GitHub changes.','',
'Source: e1_e2_e8_pilot/{completion,reactivity_summary,landmark_summary,monitor_summary}.csv; e4/pilot/tables/summary_estimates.csv; validation_combined/{pilot_summary,replicate_records}.csv. Rebuild using frozen Python environment: python phase2/closeout_pilots.py. AI-assisted extraction and interpretation for author review.']
(O/'BJ_Pilot_Closeout_Review.md').write_text('\n'.join(lines)+'\n')
print('Written',len(list(O.iterdir())),'review files. Verified 24 fitted pilot conditions, 48 E4 rows, 120 validation records.')

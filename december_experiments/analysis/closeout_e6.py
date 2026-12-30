"""Author-review E6 gate report; refuses incomplete/nonverified result."""
from pathlib import Path
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parent
O=R/'closeout_review'; O.mkdir(exist_ok=True)
def md(df):
 return '| '+' | '.join(map(str,df.columns))+' |\n| '+' | '.join(['---']*len(df.columns))+' |\n'+'\n'.join('| '+' | '.join(str(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
assert (R/'e6_full.exit').read_text().strip()=='0'
assert len(list((R/'e6_full/raw').glob('*/rep_*.parquet')))==1500
p=R/'e6_full/tables/decision_rates_full.csv'
d=pd.read_csv(p); assert len(d)==798
assert set(d.stage)=={'E5_full','E6_all250','E6_new200'}
for stage,n in [('E5_full',500),('E6_all250',250),('E6_new200',200)]:
 assert d.loc[d.stage==stage,'n_replicates'].eq(n).all()
q=d[d.stage.str.startswith('E6')].copy()
q['paired_bias_mcse_le_001']=q.bias_mcse.le(.01)
q['decision_80_exact_lower']=q.correct_decisive_ci_lo.ge(.8)
q['coverage_contains_nominal_95']=q.coverage_conditional_ci_lo.le(.95)&q.coverage_conditional_ci_hi.ge(.95)
# "Contains nominal" is descriptive, not proof of calibrated coverage.
keys=['scenario','pair','strategy','rule','window','metric','protocol','reference_target']
assert not q.duplicated(['stage']+keys).any()
q.to_csv(O/'e6_gate_review_all_cells.csv',index=False)
rows=[]
for (stage,nc,metric),g in q.groupby(['stage','negative_control','metric']):
 rows.append(dict(stage=stage,no_creatinine_signal=nc,metric=metric,cells=len(g),correct_decision_80_point=int(g.reaches_80_percent_point_estimate.sum()),correct_decision_80_lower95=int(g.decision_80_exact_lower.sum()),paired_bias_mcse_le_001=int(g.paired_bias_mcse_le_001.sum()),mean_burden_gate=int(g.burden_gate.sum()) if metric=='sensitivity' else 'NA',coverage_min=g.coverage_conditional_rate.min(),coverage_max=g.coverage_conditional_rate.max(),max_bias_mcse=g.bias_mcse.max()))
s=pd.DataFrame(rows);s.to_csv(O/'e6_gate_counts.csv',index=False)
h=d[(d.strategy=='cv')&(d.reference_target=='reference') & np.isclose(d.event_proportion,.1) & ((d.metric=='auroc')|((d.rule=='run')&(d.window=='study')))].copy()
h=h[['stage','negative_control','K','N','pair','protocol','n_replicates','correct_decisive_n','correct_decisive_rate','correct_decisive_ci_lo','correct_decisive_ci_hi','coverage_conditional_rate','bias_mcse','regret_change_mean','regret_change_mcse','detector_test_burden','cusum_test_burden','within_replicate_both_gates_mean','burden_gate']].sort_values(['negative_control','pair','protocol','K','stage'])
h.to_csv(O/'e6_headline_review.csv',index=False)
a=h[(h.stage!='E6_new200')&(~h.negative_control)].copy()
a=a[['stage','K','pair','protocol','correct_decisive_rate','correct_decisive_ci_lo','correct_decisive_ci_hi','coverage_conditional_rate','bias_mcse','detector_test_burden','cusum_test_burden','within_replicate_both_gates_mean']]
def display(df,cols):
 df=df.copy()
 for c in cols:df[c]=df[c].map(lambda v:f'{v:.3f}' if pd.notna(v) else 'NA')
 return md(df)
report=['# E6 final computational review — author decision required','',
 'Runner success marker, 1,500 raw replicate files, 798 grouped report rows verified. The upstream full report checks exact replicate coverage, key uniqueness, 42,000 comparison records and all 300 pilot-file hashes. This review uses existing outputs only, not new fits. No universal threshold conclusion.','',
 '## Gate counts','',
 display(s,['coverage_min','coverage_max','max_bias_mcse']),'',
 'The 80% rule is the proportion of nonzero-reference comparisons in which the paired interval excludes zero in the correct direction. It is not accuracy, power under a formal point null, or sensitivity. The lower exact confidence bound reaching 80% is distinguished from the point estimate reaching 80%. AUROC rows have no alarm-burden test. Bias MCSE is not the only precision consideration; inspect every headline estimand and regret MCSE.','',
 '## Fixed-10% signal arm, primary CV contrasts','',
 display(a,list(a.columns[4:])),'',
 'K20 is the E5 reference anchor with 500 replicates; K40–160 are E6 with 250 per condition. E6 new-only 200 is a sensitivity analysis excluding the pilot, not independent clinical validation. Both signal and no-creatinine-signal arms and all new-only rows are in e6_headline_review.csv. Near-zero-reference comparisons and exact MC intervals are retained in e6_gate_review_all_cells.csv.','',
 'Only cell-level descriptive results are authorized at this point. Author review must define which headline comparisons meet precision and coverage expectations, and whether burdens are sufficiently comparable. No claim of a universal minimum count, exact point-null type I error, clinical calibration or accuracy. Pilot comparators, E1 failed density gate, E2 holdout and external validity remain independent limitations.','',
 'Source: e6_full/tables/decision_rates_full.csv; e6_full/tables/BJ_E6_Full_Report.md. Rebuild: python phase2/closeout_e6.py after the approved runner and report exit successfully. AI-assisted summary, author review pending.']
(O/'BJ_E6_Closeout_Review.md').write_text('\n'.join(report)+'\n')
print('E6 closeout review written; all full rows retained; no pass asserted for scientific claims.')

"""Report only the complete 20-replicate feasibility stage (not extension)."""
from pathlib import Path
import pandas as pd
import numpy as np
p=Path(__file__).resolve().parent
r=p/'validation_pilot'
d=pd.read_csv(r/'replicate_records.csv')
assert len(d)==60 and not d.duplicated(['K','rep','method']).any()
assert set(d.K)=={5,10,20,40}
assert d.groupby(['K','method']).rep.apply(lambda v:set(v)==set(range(1,6))).all()
s=pd.read_csv(r/'pilot_summary.csv')
lines=['# Validation comparator feasibility — first 20/20 replicates (23 December 2026)',
'', 'Exactly five replicates per core K (N=200); three methods per replicate. Only the initial stage is included here, and the predeclared identical 6–10 extension is running. This is a feasibility result, not full-scale evidence. No clinical validation.','','## AUROC error relative to independent synthetic test','',
'Values are mean estimate minus weighted independent reference; positive indicates optimism, negative pessimism. Bootstrap estimates use 30 patient-cluster draws (undefined draws not replaced).','','| K | Method | Apparent | CV | .632 | .632+ | Mean defined draws |','|---:|---|---:|---:|---:|---:|---:|']
for row in s.itertuples():
    if row.method not in ('lr','lgbm'):continue
    lines.append(f'| {row.K} | {row.method} | {row.app_auc_error_mean:+.3f} | {row.cv_auc_error_mean:+.3f} | {row.auc632_error_mean:+.3f} | {row.auc632plus_error_mean:+.3f} | {row.boot_defined_mean:.1f}/30 |')
lines+=['','Every reported .632+ mean error is closer to zero than its .632 counterpart in this first pilot. With five replicates and 30 bootstrap draws, this is descriptive only (not evidence of universal advantage). At K=5 the mean defined count was 25.4/30 for both methods.','','## Paired expanded LightGBM grid versus original','',
'Contrasts below are expanded minus original for exactly matched simulated replicates. Mean and Monte Carlo SE, not a significance test.','','| K | Test AUROC difference (MCSE) | Test AP difference (MCSE) | Apparent AUROC error difference (MCSE) |','|---:|---:|---:|---:|']
a=d[d.method=='lgbm_expanded'].merge(d[d.method=='lgbm'],on=['K','rep'],suffixes=('_expanded','_original'),validate='one_to_one')
for k,g in a.groupby('K'):
    z=[g.test_auc_expanded-g.test_auc_original,g.test_ap_expanded-g.test_ap_original,(g.app_auc_expanded-g.test_auc_expanded)-(g.app_auc_original-g.test_auc_original)]
    def show(x):return f'{x.mean():+.4f} ({x.std(ddof=1)/np.sqrt(len(x)):.4f})'
    lines.append(f'| {k} | '+' | '.join(show(x) for x in z)+' |')
lines+=['','## Nested CV (LR, patient-average Brier only)','','| K | NCV coverage | Naive coverage | Mean NCV width | Mean naive width |','|---:|---:|---:|---:|---:|']
for row in s[s.method=='lr'].itertuples():
    lines.append(f'| {row.K} | {int(round(row.ncv_covered_mean*5))}/5 | {int(round(row.naive_covered_mean*5))}/5 | {row.ncv_width_mean:.4f} | {row.naive_width_mean:.4f} |')
lines+=['','Observed 5/5 coverage for both methods in each cell is not evidence of near-nominal coverage (even 5/5 yields a two-sided exact 95% binomial interval of approximately 0.478–1.000). NCV widths were greater in each cell. Target is inverse-sampling-weighted patient-average Brier, not AUROC or original landmark-average Brier. No claim of superiority or general calibration.','','## Next gate','','Extension (rep IDs 6–10) was launched after the initial computation completed. Review combined ten-replicate summaries, defined draws, MSE clipping, and method-selection variability before selecting any further full-scale experiment. No change to predeclared methods or settings. Source: validation_pilot/replicate_records.csv, pilot_summary.csv and frozen run_spec.json.']
(p/'BJ_Validation_Initial_20_Report.md').write_text('\n'.join(lines)+'\n')
print('Validated 20 files / 60 rows; wrote first-stage feasibility report.')

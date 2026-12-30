"""Supplemental descriptive reporting. Run after the frozen E6 pilot completes."""
from pathlib import Path
import sys, re, json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]/'digital_twin_kidney-main'
sys.path.insert(0,str(ROOT/'scripts'))
from report_e6 import read_grid, rates_for
from run_e6 import configs,verify_e5
from run_e5 import configs as e5_configs
P=ROOT.parent/'phase2'; E5=P/'e5_full'; E6=P/'e6_pilot'; T=E6/'tables'; T.mkdir(exist_ok=True)
verify_e5(E5)
assert (P/'e6_pilot.exit').read_text().strip()=='0'
D=pd.concat([read_grid(E5,e5_configs(),500).assign(stage='E5_full'),read_grid(E6,configs(),50).assign(stage='E6_pilot')],ignore_index=True)
assert len(D)==106400
s=pd.read_csv(T/'decision_rates.csv',keep_default_na=False,na_values=[''])
assert len(s)==546,(len(s),s.groupby('stage').size())
keys=['stage','scenario','pair','strategy','rule','window','metric','protocol']
rows=[]
def avg(v):
 a=np.asarray(v,dtype=float);a=a[np.isfinite(a)]
 return (float(a.mean()),float(a.std(ddof=1)/np.sqrt(len(a))),len(a)) if len(a)>1 else (float(a[0]) if len(a) else np.nan,np.nan,len(a))
for key,g in D.groupby(keys,dropna=False):
 for ref in ['reference','reference_split'] if g.strategy.iloc[0]=='split' else ['reference']:
  r=g[ref].to_numpy(float);e=g.estimate.to_numpy(float);lo=g.ci_lo.to_numpy(float);hi=g.ci_hi.to_numpy(float)
  valid=np.isfinite(r);call=np.isfinite(lo)&np.isfinite(hi)&(lo>0);plain=np.isfinite(e)&(e>0)
  abst=np.where(valid,np.maximum(r,0)-np.where(call,r,0),np.nan);point=np.where(valid,np.maximum(r,0)-np.where(plain,r,0),np.nan)
  rec={**dict(zip(keys,key)),'reference_target':ref}
  vals={'estimate':e,'reference':r,'bias':e-r,'interval_width':hi-lo,'regret_ci':abst,'regret_point':point,'regret_change':abst-point}
  if g.metric.iloc[0]=='sensitivity':
   a,b=('split_test_burden_a','split_test_burden_b') if ref=='reference_split' else ('test_burden_a','test_burden_b')
   aa=g[a].to_numpy(float);bb=g[b].to_numpy(float)
   vals.update(detector_burden=aa,cusum_burden=bb,burden_gap=aa-bb,within_replicate_both_gates=((aa>=.45)&(aa<=.58)&(bb>=.49)&(bb<=.51)))
  for k,v in vals.items():
   rec[k],rec[k+'_mcse'],rec[k+'_n']=avg(v)
  rows.append(rec)
x=pd.DataFrame(rows);x.to_csv(T/'descriptive_estimates_regret.csv',index=False)
# Benchmark is exploratory and is separated by pair, strategy, reference and monitoring definitions.
f=s[np.isclose(s.event_proportion,.10)&~s.negative_control].copy()
ladder=[]
for key,g in f.groupby(['pair','strategy','rule','window','metric','protocol','reference_target'],dropna=False):
 g=g.sort_values('K');hits=g[g.reaches_80_percent_point_estimate];certain=g[g.threshold_80_assessment=='above_or_equal_80_with_interval']
 ladder.append(dict(zip(['pair','strategy','rule','window','metric','protocol','reference_target'],key),min_tested_K_point_80=int(hits.K.min()) if len(hits) else 'not reached',min_tested_K_interval_80=int(certain.K.min()) if len(certain) else 'not reached',later_below_80=bool(len(hits) and (g.loc[g.K>hits.K.min(),'correct_decisive_rate']<.8).any()),interpretation='exploratory only; pilot cannot establish comparative claim'))
pd.DataFrame(ladder).to_csv(T/'exploratory_thresholds.csv',index=False)
# Headline summaries select CV, primary study window, common episode rule, final-refit reference.
main=f[(f.strategy=='cv')&(f.reference_target=='reference')&((f.metric=='auroc')|((f.rule=='run')&(f.window=='study')))]
main.to_csv(T/'headline_fixed_prevalence.csv',index=False)
lines=['# E6 pilot checkpoint — 22 December 2026','', '## Completion and scope','', 'E5 full results were retained unchanged. The approved E6 pilot completed six new fixed-10%-event-proportion scenarios, 50 replicates each (300 total). This is a post hoc simulation extension, not a new clinical study. No full E6 scaling was authorised.','']
p=D[D.stage=='E6_pilot'];lines += [f'- {len(p):,} E6 comparison records, {int(p.interval_defined.sum()):,} defined intervals, minimum {int(p.n_defined.min())}/1,000 defined bootstrap draws.', f'- {len(s):,} grouped summaries across E5 and E6, with split-trained and full-refit reference targets separate.', '- Four workers, locked Python 3.11.9 dependencies, no changes to the E5 engine or frozen E6 analysis settings.','']
log=(P/'e6_pilot.log').read_text();lines += ['```',log.strip().splitlines()[-1],'```','']
lines += ['## Fixed-prevalence core curve — headline descriptive comparisons','', 'Correct-direction decisive calls / nonzero independent reference differences. Inconclusive intervals are non-successes. K20 is E5 (500 replicates); K40–160 are E6 pilots (50 per row). Percentages and exact 95% binomial intervals describe Monte Carlo uncertainty, not clinical validity.','', '| Pair / protocol | K | Correct decisive | 95% interval | Coverage | Mean reference difference | Mean detector/CUSUM burden |','|---|---:|---:|---:|---:|---:|---:|']
for _,r in main.sort_values(['pair','protocol','K']).iterrows():
 burden='—' if r.metric=='auroc' else f'{r.detector_test_burden:.3f}/{r.cusum_test_burden:.3f}'
 lines.append(f'| {r.pair} / {r.protocol} | {int(r.K)} | {r.correct_decisive_rate:.1%} | {r.correct_decisive_ci_lo:.1%}–{r.correct_decisive_ci_hi:.1%} | {r.coverage_conditional_rate:.1%} | {r.reference_mean:+.3f} | {burden} |')
lines+=['','## Gates and limitations','']
q=s[s.stage=='E6_pilot'];m=q[q.metric=='sensitivity'];n=q[q.negative_control];k=q[q.correct_decisive_rate>=.8]
lines += [f'- Correct directional decisive rate at or above 80% in {len(k)}/{len(q)} E6 pilot summary cells. This is not a universal event minimum. Of those cells, {int(k.negative_control.sum())} are negative-control cells and {int((~k.burden_gate).sum())} fail mean alarm-burden matching. No strong claim is justified from the pilot; maximum correct-decision MCSE is {q.correct_decisive_mcse.max():.4f}.',f'- Both mean burden gates passed in {int(m.burden_gate.sum())}/{len(m)} E6 monitoring summary cells; the same fitted-test burden may appear in several estimand cells. The mean gate does not establish matching per replicate or risk calibration.',f'- E6 conditional interval coverage range: {q.coverage_conditional_rate.min():.1%}–{q.coverage_conditional_rate.max():.1%}. Coverage refers to finite independent synthetic reference estimates.',f'- No-creatinine-signal arms: {len(n)} summary cells. Removal of one signal does not imply zero difference for every method; use the directional and false-superiority rates in the tables, not formal Type I error.', '- Pilot replicate count is below the director’s 250+ target and does not support a definitive trend or comparative claim ladder. A claim ladder may describe computational feasibility; risk calibration and lead-time case series need separate evidence (E8 for lead time).','', '## Files and next decision','', '- `decision_rates.csv`: complete directional, coverage and negative-control metrics with MCSE and exact binomial intervals.', '- `fixed_prevalence_curve.csv`: fixed 10% curve, separated from E5’s varying prevalence.', '- `descriptive_estimates_regret.csv`: means, MCSE, bias, interval width, regret and realised burdens for each reference target.', '- `exploratory_thresholds.csv`: smallest tested event count reaching the point benchmark and interval benchmark by method and estimand; not a confirmed sample-size recommendation.', '- `headline_fixed_prevalence.csv`: focused primary-estimand view.', '', 'Author review and separate approval are required before scaling. No manuscript or GitHub changes; exact cross-platform replay of the original study and E5 precision limitations remain open. AI assistance: ChatGPT ran the frozen pilot and created descriptive summary/archive; scientific interpretation and decisions remain with the authors.']
(P/'BJ_E6_Pilot_Report.md').write_text('\n'.join(lines)+'\n')
print('E6 supplemental report complete')

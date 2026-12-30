"""Full E6 descriptive report; compare all-250 and new-only-200, not a universal minimum."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from run_e6 import configs,verify_e5
from run_e5 import configs as e5_configs
from report_e6 import read_grid,rates_for
from run_e6_full import sha,signature

def mean_mcse(x):
 x=np.asarray(x,float);x=x[np.isfinite(x)];return (x.mean(),x.std(ddof=1)/np.sqrt(len(x)),len(x)) if len(x)>1 else (x.mean() if len(x) else np.nan,np.nan,len(x))

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--e5',type=Path,required=True);p.add_argument('--pilot',type=Path,required=True);p.add_argument('--run',type=Path,required=True);a=p.parse_args();verify_e5(a.e5)
 assert (a.run.parent/'e6_full.exit').read_text().strip()=='0';cfgs=configs();import json;assert json.loads((a.run/'run_spec.json').read_text())==signature(a.pilot,cfgs)
 e5=read_grid(a.e5,e5_configs(),500);e6=read_grid(a.run,cfgs,250);assert len(e5)==98000 and len(e6)==42000
 for f in (a.pilot/'raw').glob('*/rep_*.parquet'):assert sha(f)==sha(a.run/f.relative_to(a.pilot))
 all_cfg=e5_configs()+cfgs;spec={c['scenario']['name']:(c['cohort']['n_patients'],c['cohort']['n_events'],c['events']['subclinical_fraction']==1.) for c in all_cfg}
 d=pd.concat([e5.assign(stage='E5_full'),e6.assign(stage='E6_all250'),e6[e6.rep>50].assign(stage='E6_new200')],ignore_index=True);groups=['stage','scenario','pair','strategy','rule','window','metric','protocol'];rows=[]
 for key,g in d.groupby(groups,dropna=False):
  base=dict(zip(groups,key));N,K,null=spec[base['scenario']];base.update(N=N,K=K,negative_control=null,event_proportion=K/N,n_replicates=len(g))
  for ref in ['reference','reference_split'] if base['strategy']=='split' else ['reference']:
   rr={**base,'reference_target':ref,**rates_for(g,ref)};r=g[ref].to_numpy(float);e=g.estimate.to_numpy(float);lo=g.ci_lo.to_numpy(float);hi=g.ci_hi.to_numpy(float);call=np.isfinite(lo)&np.isfinite(hi)&(lo>0);plain=np.isfinite(e)&(e>0)
   regret=lambda select:np.where(np.isfinite(r),np.maximum(r,0)-np.where(select,r,0),np.nan)
   vals={'estimate':e,'reference':r,'bias':e-r,'interval_width':hi-lo,'regret_ci':regret(call),'regret_point':regret(plain),'regret_change':regret(call)-regret(plain)}
   if base['metric']=='sensitivity':
    aa,bb=('split_test_burden_a','split_test_burden_b') if ref=='reference_split' else ('test_burden_a','test_burden_b');x=g[aa].to_numpy(float);y=g[bb].to_numpy(float)
    vals.update(detector_burden=x,cusum_burden=y,burden_gap=x-y,within_replicate_both_gates=((x>=.45)&(x<=.58)&(y>=.49)&(y<=.51)))
   for n,v in vals.items():rr[n+'_mean'],rr[n+'_mcse'],rr[n+'_n']=mean_mcse(v)
   rr['comparative_claim_status']='requires_author_review' if base['stage']!='E6_new200' else 'new_only_sensitivity_not_independent_confirmation'
   rows.append(rr)
 s=pd.DataFrame(rows);assert len(s)==798;out=a.run/'tables';out.mkdir(exist_ok=True);s.to_csv(out/'decision_rates_full.csv',index=False)
 f=s[np.isclose(s.event_proportion,.10)];f.to_csv(out/'fixed_prevalence_full.csv',index=False)
 main=f[(~f.negative_control)&(f.strategy=='cv')&(f.reference_target=='reference')&((f.metric=='auroc')|((f.rule=='run')&(f.window=='study')))]
 main.to_csv(out/'headline_fixed_prevalence_full.csv',index=False)
 thresholds=[];core=f[~f.negative_control];
 for stage in ['E6_all250','E6_new200']:
  c=core[core.stage.isin(['E5_full',stage])]
  for key,g in c.groupby(['pair','strategy','rule','window','metric','protocol','reference_target'],dropna=False):
   hit=g[g.reaches_80_percent_point_estimate];certain=g[g.threshold_80_assessment=='above_or_equal_80_with_interval'];thresholds.append(dict(zip(['pair','strategy','rule','window','metric','protocol','reference_target'],key),stage=stage,min_K_point_80=int(hit.K.min()) if len(hit) else 'not reached',min_K_interval_80=int(certain.K.min()) if len(certain) else 'not reached',status='requires coverage, burden and author review'))
 pd.DataFrame(thresholds).to_csv(out/'thresholds_full.csv',index=False)
 lines=['# E6 full-run report (descriptive, author review pending)','',f'250 replicates per six scenarios; {len(e6):,} records, {int(e6.interval_defined.sum()):,} defined intervals. All 300 pilot replicate files hash-match. New-only 200 reported separately; fixed 10% event proportion, E5 K20 anchor.','']
 for stage in ['E6_all250','E6_new200']:
  q=s[s.stage==stage];m=q[q.metric=='sensitivity'];hit=q[q.correct_decisive_rate>=.8];lines += [f'## {stage}',f'- {len(hit)}/{len(q)} cells reach 80% by point estimate; {int((~hit.negative_control).sum())} core cells. {int((~hit.burden_gate).sum())} threshold-reaching cells fail burden gate.',f'- {int(m.burden_gate.sum())}/{len(m)} monitoring cells pass both mean burden gates.',f'- Correct-decision MCSE maximum {q.correct_decisive_mcse.max():.4f}; paired-bias MCSE maximum {q.bias_mcse.max():.4f}; conditional coverage {q.coverage_conditional_rate.min():.1%}–{q.coverage_conditional_rate.max():.1%}.','']
 lines += ['No universal event minimum, clinical accuracy, or exact-null type-I error claim. Mean alarm-burden matching does not ensure matching per replicate. Review the full tables, including negative controls, coverage and precision, prior to any manuscript edits. No parameter changes or threshold recalibration from pilot findings. New-only results are a sensitivity analysis, not an independent clinical validation.']
 (out/'BJ_E6_Full_Report.md').write_text('\n'.join(lines)+'\n');print(f'Wrote {len(s)} grouped summaries, {len(e6)} E6 records')
if __name__=='__main__':main()

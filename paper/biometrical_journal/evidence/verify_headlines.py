"""Verify selected rounded manuscript headline numbers against bundled summaries.
Does not rerun simulations or establish scientific/clinical validity."""
from pathlib import Path
import pandas as pd
E=Path(__file__).resolve().parent
def read(name): return pd.read_csv(E/name)
count=0
def check(label,actual,expected,tol=0):
    global count
    assert abs(actual-expected)<=tol+1e-12, (label,actual,expected)
    count+=1
    print(f'PASS {label}: {actual}')
c=read('draft_core_discrimination.csv').set_index(['K','method'])
for method,v in [('lr',.212),('lgbm',.392)]: check(method+' optimism K5',c.loc[(5,method),'bias_auroc_apparent'],v,.0005)
for method,auc,ap,lift in [('lr',.645,.00521,2.07),('calendar',.690,.00507,2.01)]:
    r=c.loc[(5,method)]
    check(method+' AUROC',r.mean_auroc,auc,.0005)
    check(method+' AP',r.mean_auprc,ap,.000005)
    check(method+' lift',r.reference_lift,lift,.005)
r=read('archived_robustness_overview.csv').set_index('claim')
for label,n in [('lr: positive apparent AUROC optimism',50),('lgbm: positive apparent AUROC optimism',50),('lr: CV reduces absolute AUROC error vs apparent',48),('lgbm: CV reduces absolute AUROC error vs apparent',50),('lr: pooled CV coverage below 95%',46),('lgbm: pooled CV coverage below 95%',50)]:
    check(label,r.loc[label,'holds'],n)
e=read('e6_gate_counts.csv')
for stage,total in [('E6_all250',11),('E6_new200',10)]:
    d=e[e.stage==stage]
    check(stage+' cells',d.cells.sum(),252)
    check(stage+' signal cells',d[~d.no_creatinine_signal].cells.sum(),126)
    check(stage+' signal point gate',d[~d.no_creatinine_signal].correct_decision_80_point.sum(),0)
    check(stage+' point gate',d.correct_decision_80_point.sum(),total)
    check(stage+' monitoring cells',d[d.metric=='sensitivity'].cells.sum(),216)
    check(stage+' monitoring burden gate',d.mean_burden_gate.sum(),0)
h=read('e6_headline_review.csv')
h=h[(h.stage=='E6_all250')&(~h.negative_control)&(h.K==160)].set_index(['pair','protocol'])
for pair,prot,rate,lo,hi in [('hybrid-lr','landmark',.160,.117,.211),('lr-calendar','landmark',.028,.011,.057),('lr_d14-cusum','fitted',.488,.425,.552)]:
    row=h.loc[(pair,prot)]
    for col,value in [('correct_decisive_rate',rate),('correct_decisive_ci_lo',lo),('correct_decisive_ci_hi',hi)]: check(pair+' '+col,row[col],value,.0005)
row=h.loc[('lr_d14-cusum','fitted')]
for col,value in [('detector_test_burden',.482),('cusum_test_burden',.483),('within_replicate_both_gates_mean',.232)]: check(col,row[col],value,.0005)
t=read('descriptive_top_method_changes.csv')
check('top AUROC versus AP differs',sum(t.auroc_top!=t.auprc_top),30)
p=read('calendar_pairs.csv').query("metric=='auroc'").sort_values('K')
for K,n in zip(p.K,[.947,.976,.980,.506]): check(f'calendar exceeds LR AUROC K{K}',p.loc[p.K==K,'higher_fraction'].iloc[0],n,.0005)
b=read('e5_burden_summary.csv').query("rep_group=='all_500'")
for protocol,det,both in [('fitted',42,31),('oof',27,23)]:
    z=b[b.protocol==protocol];check(protocol+' E5 conditions',len(z),42);check(protocol+' detector gate',z.detector_mean_gate.sum(),det);check(protocol+' joint gate',z.both_mean_gate.sum(),both)
s=read('e5_summary.csv').query("rep_group=='all_500'")
for metric,lo,hi in [('auroc',.488,.890),('sensitivity',.090,.902)]:
    x=s[s.metric==metric].coverage_conditional
    check(metric+' E5 coverage minimum',x.min(),lo,.0005);check(metric+' E5 coverage maximum',x.max(),hi,.0005)
a=read('draft_monitoring_panel_A.csv').set_index(['K','method'])
for method,sens,burden in [('cusum',.356,.503),('lr',.229,.551)]:
    check(method+' K10 sensitivity',a.loc[(10,method),'mean_sens'],sens,.0005)
    check(method+' K10 burden',a.loc[(10,method),'mean_burden_py'],burden,.0005)
print(f'{count} selected numerical checks passed; not a complete independent reproduction.')

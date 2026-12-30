"""Draft Table 2 from archived E7, not pending experiments.
Generate a full precision CSV and concise LaTeX fragment.
"""
from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent;root=p.parent
d=pd.read_csv(root/'phase2/e7/reference_auroc_auprc_lift_h30.csv')
d=d[d.scenario.isin([f'core_K{k}' for k in (5,10,20,40)])].copy()
d['K']=d.scenario.str.split('K').str[-1].astype(int)
names={'calendar':'Calendar','lr':'LR','lgbm':'LightGBM','hybrid':'Hybrid','cusum':'CUSUM','rcv':'RCV'}
d['method_display']=d.method.map(names);d['order']=d.method.map({k:i for i,k in enumerate(names)})
d=d.sort_values(['K','order'])
assert len(d)==24 and not d.duplicated(['K','method']).any() and d.horizon.eq(30).all()
columns=['K','method','method_display','n_auroc','mean_prevalence','mean_auroc','mcse_mean_auroc','mean_auprc','mcse_mean_auprc','reference_lift','reference_lift_mcse','bias_auroc_apparent','mcse_bias_auroc_apparent','bias_auroc_cv','mcse_bias_auroc_cv','bias_auprc_apparent','mcse_bias_auprc_apparent','bias_auprc_cv','mcse_bias_auprc_cv']
d[columns].to_csv(p/'draft_core_discrimination.csv',index=False)
# Reference AP shown in 10^-3 units, avoiding tiny decimal strings; MCSE in same units.
def fmt(x,m=1,n=3,sign=False):return format(float(x)*m,('+' if sign else '')+f'.{n}f')
def pair(x,e,m=1,n=3,sign=False):return f'{fmt(x,m,n,sign)} ({fmt(e,m,n)})'
lines=[r'\begin{table}[htbp]',r'\centering',r'\caption{Archived core 30-day landmark discrimination and apparent/pooled-CV AUROC bias. Entries are means (Monte Carlo standard errors). Average precision is displayed in units of $10^{-3}$; lift divides AP by weighted reference landmark prevalence. Reference performance is evaluated in the independent synthetic sample.}' ,r'\label{tab:draft-core-discrimination}',r'\begin{tabular}{rlrrrrr}',r'\toprule',r'$K$ & Method & Ref. AUROC & Ref. AP ($\times 10^3$) & Ref. lift & App. bias & CV bias \\',r'\midrule']
for k,g in d.groupby('K',sort=True):
 for i,r in enumerate(g.itertuples()):
  values=[str(k) if i==0 else '',r.method_display,pair(r.mean_auroc,r.mcse_mean_auroc),pair(r.mean_auprc,r.mcse_mean_auprc,1000,2),pair(r.reference_lift,r.reference_lift_mcse,1,2),pair(r.bias_auroc_apparent,r.mcse_bias_auroc_apparent,sign=True),pair(r.bias_auroc_cv,r.mcse_bias_auroc_cv,sign=True)]
  lines.append(' & '.join(values)+r' \\')
 if k!=40:lines.append(r'\midrule')
lines += [r'\bottomrule',r'\end{tabular}',r'\par\smallskip{\footnotesize Core development replicate counts: 1000 at $K=5$, 500 at each other $K$. Reference AP/lift is not clinical predictive value. Bias is estimate minus reference; additional AP bias results in Supporting Information.}',r'\end{table}']
(p/'draft_core_discrimination.tex').write_text('\n'.join(lines)+'\n')
print(d[['K','method_display','mean_auroc','mean_auprc','reference_lift']].to_string(index=False))

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
E=Path(__file__).resolve().parent; O=E.parent; F=O/'figures'
c=pd.read_csv(E/'draft_core_discrimination.csv')
a=pd.read_csv(E/'draft_monitoring_panel_A.csv'); b=pd.read_csv(E/'draft_monitoring_panel_B.csv')
def table(cap,label,spec,headers,rows):
    return '\\begin{table}[p]\n\\centering\\small\n\\caption{'+cap+'}\\label{'+label+'}\n\\begin{adjustbox}{max width=\\textwidth,max totalheight=0.76\\textheight}\n\\begin{tabular}{'+spec+'}\\toprule\n'+headers+' \\\\\n\\midrule\n'+'\n'.join(' & '.join(map(str,r))+' \\\\' for r in rows)+'\n\\bottomrule\\end{tabular}\\end{adjustbox}\\end{table}\n'
d=[
('Baseline creatinine','$B_i$ log-normal; median 1.40 mg/dL; log-SD 0.25','A'),
('Drift; measurement noise','Annual drift $N(0,0.05^2)$; $\\sigma_w=0.07$ (alternatives 0.05, 0.10)','A; R'),
('Routine schedule','7 d to day 90; 14 d to 180; 30 d thereafter; sparse/intensive alternatives','S; A'),
('Missingness; tacrolimus','0.15 missing; trough recorded at 70\\% of draws','A'),
('Event patients','Exactly $K=5,10,20,40$ of $N=200$ in core','D'),
('IPV-associated multiplier','2.40 at IPV $\\geq30\\%$; first-year application assumed','S; A'),
('Diagnosis timing','Truncated exponential, days 60--365, scale 100 d','A'),
('Prodrome','Median 14 d; relative rise at diagnosis 0.30; both log-SD 0.3','A'),
('Non-rejection changes','Rate 0.4 per patient-year; peak median increase 20\\%','A'),
('Fixed-prevalence extension','$(N,K)=(400,40),(800,80),(1600,160)$ in signal and no-signal arms','D'),
]
t1=table('Core generative parameters and design settings. S: sourced from literature; R: selected within a published range; A: simulation assumption; D: experimental design. Full provenance and alternatives are in Supporting Information.','tab:design','p{.24\\textwidth}p{.61\\textwidth}l','Parameter & Settings & Status',d)
rows=[]
for _,r in c.iterrows():
 rows.append((str(int(r.K)),r.method_display,f'{r.mean_auroc:.3f}',f'{r.mean_auprc*1000:.2f}',f'{r.reference_lift:.2f}',f'{r.bias_auroc_apparent:+.3f} ({r.mcse_bias_auroc_apparent:.3f})',f'{r.bias_auroc_cv:+.3f} ({r.mcse_bias_auroc_cv:.3f})'))
t2=table('Archived core 30-day landmark performance ($N=200$). Means of reference AUROC, average precision (AP displayed in units of $10^{-3}$), prevalence-relative lift and apparent/pooled-CV AUROC bias (MCSE in parentheses). There are 1\,000 replicates at five event patients and 500 at other counts. Full reference MCSEs appear in the accompanying CSV.','tab:core','rlrrrrr','$K$ & Method & AUROC & AP $\\times 10^3$ & Lift & App. bias (MCSE) & CV bias (MCSE)',rows)
# Two panels in one table, preserving distinct estimands and captions.
rows=[]
for _,r in a.sort_values(['K','method']).iterrows():
 if r.method not in ['cusum','lr']:continue
 rows.append((int(r.K),r.method.upper(),f'{r.mean_sens:.3f} ({r.mcse_sens:.3f})',f'{r.mean_burden_py:.3f}',f'{r.mean_fa_py:.3f}',f'{r.mean_lead:.1f}'))
t3=table('Panel A: archived harmonised landmark LR and CUSUM, common run rule, prodrome-locked window; target 0.5 total episodes per patient-year. Sensitivity (MCSE), realised total burden, false alarms per patient-year outside windows and median lead among caught events (days).','tab:monitor','rlrrrr','$K$ & Method & Sens. (MCSE) & Total burden & False alarms & Lead',rows)
rows=[]
for _,r in b.iterrows():
 rows.append((int(r.K),r.protocol,f'{r.sensitivity_detector:.3f}',f'{r.sensitivity_cusum:.3f}',f'{r.difference_detector_minus_cusum:+.3f} ({r.difference_mcse:.3f})',f'{r.detector:.3f}',f'{r.cusum:.3f}','Yes' if r.both_mean_gate else 'No'))
# separate table as same table continued via counter adjustment; captions identify panel
t3b=table('Panel B: E5 post hoc detector versus CUSUM, common run rule, study window, independent full-refit reference, 500 replicates per core condition. Signed difference (detector minus CUSUM) with MCSE; realised total burden for each method; whether both mean bands were met. Fitted and out-of-fold (OOF) development calibration protocols are distinguished.','tab:monitor-b','rlrrrrrl','$K$ & Protocol & Det. sens. & CUSUM sens. & Difference (MCSE) & Det. burden & CUSUM burden & Gate',rows)
t3=t3.removesuffix('\\end{table}\n')+'\n\\medskip\n'+t3b.replace('\\begin{table}[p]\n\\centering\\small\n','',1).replace('\\caption{','\\caption*{',1).replace('\\label{tab:monitor-b}','',1)
recs=[
('Independent units','Report event-patient counts separately from landmark observations.','At $K=5$, AUROC RMSE $\\geq0.13$ for every multivariable validation strategy.'),
('Patient-level validation','Split, tune and resample patients; test temporal leakage.','Repeated visits are dependent; positive-control leakage gate detected noncausal scores.'),
('Error and uncertainty','Report apparent optimism, validation bias, variation and interval coverage.','Apparent LR/LightGBM bias 0.212/0.392 at $K=5$.'),
('Simple baselines','Include calendar model; report AUROC and AP with landmark prevalence.','Highest mean method changed in 30/50 archived scenarios.'),
('Decision criteria','Prespecify pair contrasts and inconclusive outcomes.','No E6 signal-arm cell achieved the 80\\% benchmark (post hoc).'),
('Alarm burden','Report target, actual total burden, false alarms and episode definitions.','No E6 monitoring cell passed both mean burden bands (post hoc).'),
('Timing and lead','Distinguish onset-referenced and diagnosis-referenced alarm timing.','No-creatinine-signal alarms can occur in diagnosis windows.'),
('Generalisability','Report mechanism assumptions and independent evaluation limits.','No clinical data or confirmed held-out variant.')
]
t4=table('Provisional study-derived recommendations for rare-event longitudinal comparisons. These are not validated universal eligibility rules.','tab:recommend','p{.17\\textwidth}p{.37\\textwidth}p{.38\\textwidth}','Domain & Recommendation & Evidence',recs)
(O/'tables.tex').write_text(t1+t2+t3+t4)
# Regenerate main figures using exact source records with BJ terminology.
s=pd.read_csv(E/'core_auroc_validation_source.csv')
s=s[(s.scenario.isin(['core_K5','core_K10','core_K20','core_K40']))&(s.horizon==30)&(s.metric=='auroc')].copy()
s['K']=s.scenario.str.extract(r'K(\d+)').astype(int)
s.to_csv(E/'core_auroc_validation_source.csv',index=False)
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
cols={'apparent':'#B24E35','cv':'#326A8F','cv_fold':'#547D54','split':'#8A669E','boot':'#A87C34','rcv':'#5C777B'}
labels={'apparent':'Apparent','cv':'Pooled CV','cv_fold':'Fold-wise CV','split':'Single split','boot':'Bootstrap correction','rcv':'Repeated CV'}
fig,axs=plt.subplots(2,2,figsize=(7.2,5.4),sharex=True,layout='constrained')
for ax,method,title in zip(axs.flat,['calendar','lr','lgbm','hybrid'],['Calendar','LR','LightGBM','Hybrid']):
 q=s[s.method==method]
 for st in cols:
  g=q[q.strategy==st].sort_values('K')
  if len(g):ax.errorbar(g.K,g.bias,yerr=1.96*g.mcse_bias,marker='o',ms=3,lw=1,color=cols[st],label=labels[st],capsize=2)
 ax.axhline(0,c='.4',ls='--',lw=.8);ax.set_title(title);ax.set_xticks([5,10,20,40]);ax.set_ylabel('AUROC bias');ax.grid(axis='y',alpha=.2)
for ax in axs[1]:ax.set_xlabel('Development event patients')
legend={l:h for ax in axs.flat for h,l in zip(*ax.get_legend_handles_labels())}; handles=list(legend.values()); lab=list(legend)
fig.legend(handles,lab,loc='outside lower center',ncols=3,fontsize=8)
fig.savefig(F/'bj_optimism.pdf');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(7.2,3.5),sharey=True,layout='constrained')
for ax,method,title in zip(axs,['lr','lgbm'],['LR','LightGBM']):
 q=s[s.method==method]
 for st in ['apparent','cv','cv_fold','split','boot','rcv']:
  g=q[q.strategy==st].sort_values('K')
  if len(g): ax.plot(g.K,g.sd_err,marker='o',ms=3,lw=1,color=cols[st],label=labels[st])
 g=q[q.strategy=='apparent'].sort_values('K');ax.plot(g.K,g.sd_true,ls='--',color='black',label='Reference AUROC SD')
 ax.set_xticks([5,10,20,40]);ax.set_title(title);ax.set_xlabel('Development event patients');ax.grid(axis='y',alpha=.2)
axs[0].set_ylabel('Standard deviation across replicates')
handles,lab=axs[0].get_legend_handles_labels();fig.legend(handles,lab,loc='outside lower center',ncols=3,fontsize=8)
fig.savefig(F/'bj_variance.pdf');plt.close(fig)
# AMOC original full archived reference summaries, common core visual; preserve units.
u=pd.read_csv(E/'amoc_reference_source.csv')
u=u[(u.scenario.isin(['core_K5','core_K40']))&(u.horizon==30)&u.strategy.str.startswith('amoc@')&u.metric.isin(['fa_py','sens'])].copy()
u.to_csv(E/'amoc_reference_source.csv',index=False)
print('AMOC rows',len(u))
if len(u):
 piv=u.pivot_table(index=['scenario','method','strategy'],columns='metric',values='mean').reset_index()
 fig,axs=plt.subplots(1,2,figsize=(7.2,3.6),sharey=True,layout='constrained')
 for ax,sc in zip(axs,['core_K5','core_K40']):
  for m,g in piv[piv.scenario==sc].groupby('method'):
   g=g.dropna(subset=['fa_py','sens']).sort_values('fa_py')
   ax.plot(g.fa_py,g.sens,marker='o',ms=3,label=m)
  ax.set_title(sc.replace('core_K','K = '));ax.set_xlabel('False alarms per patient-year');ax.grid(alpha=.2)
 axs[0].set_ylabel('Sensitivity (prodrome-locked window)')
 handles,lab=axs[0].get_legend_handles_labels();fig.legend(handles,lab,loc='outside lower center',ncols=3,fontsize=8)
 fig.savefig(F/'bj_amoc.pdf');plt.close(fig)
print('Generated tables and figures')

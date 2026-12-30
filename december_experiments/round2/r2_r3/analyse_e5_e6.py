"""Post hoc R2/R3 reanalysis of archived results (no new fitting).
Run: python analyse_e5_e6.py --experiments PATH/december_experiments --out PATH
"""
from pathlib import Path
import argparse, re
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
from scipy.stats import beta
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from math import sqrt

p=argparse.ArgumentParser()
p.add_argument('--experiments',type=Path,required=True)
p.add_argument('--out',type=Path,required=True)
a=p.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
R=a.experiments/'results'
CELL=['scenario','pair','strategy','rule','window','metric','protocol']

def read(run,expected,n_per):
    raw=R/run/'raw'
    paths=sorted(raw.rglob('rep_*.parquet'))
    assert len(paths)==expected,(run,len(paths))
    d=ds.dataset([str(x) for x in paths],format='parquet').to_table().to_pandas()
    assert len(d)==expected*28,(run,len(d))
    assert not d.duplicated(CELL+['rep']).any()
    counts=d.groupby(CELL,dropna=False).size()
    assert (counts==n_per).all(),(run,counts.value_counts().to_dict())
    for sc,g in d.groupby('scenario'):
        assert set(g.rep)==set(range(1,n_per+1)),sc
    return d

def moments(x):
    x=np.asarray(x,float); x=x[np.isfinite(x)]
    return (float(np.mean(x)), float(np.std(x,ddof=1)/sqrt(len(x))),len(x)) if len(x)>1 else (float(np.mean(x)) if len(x) else np.nan,np.nan,len(x))

def ci_prop(k,n):
    return (float(beta.ppf(.025,k,n-k+1)) if k else 0.,float(beta.ppf(.975,k+1,n-k)) if k<n else 1.)

def props(row,key,vals):
    v=np.asarray(vals,bool); k=int(v.sum()); n=len(v)
    row[key]=k/n;row[key+'_n']=n;row[key+'_hits']=k
    row[key+'_mcse']=sqrt((k/n)*(1-k/n)/n)
    row[key+'_lo'],row[key+'_hi']=ci_prop(k,n)

E5=read('e5_full',3500,500)
E6=read('e6_full',1500,250)
frames=[]
for stage,D in [('E5_full',E5),('E6_all250',E6),('E6_new200',E6[E6.rep>50])]:
    for keys,g in D.groupby(CELL,dropna=False,sort=True):
        h=dict(zip(CELL,keys))
        # Original E5 n=200 and E6 fixed 10%; only one E5 K20 anchor per signal.
        h.update(stage=stage,N=200 if stage=='E5_full' else int(re.search(r'N(\d+)',keys[0]).group(1)),
                 K=int(re.search(r'K(\d+)$',keys[0]).group(1)),
                 negative_control=('null' in keys[0]))
        h['event_proportion']=h['K']/h['N']
        h['cusum_implementation']=('reset' if h['metric']=='sensitivity' else 'not_applicable')
        h['episode_convention']=({'run':'consecutive alarmed-draw runs for both methods','native':'detector runs; each reset CUSUM alarm','refr30':'30-day refractory for both methods'}.get(h['rule'],'not_applicable'))
        for ref_target in ['reference']+(['reference_split'] if h['strategy']=='split' else []):
            r=h.copy();r['reference_target']=ref_target
            ref=g[ref_target].astype(float);est=g.estimate.astype(float)
            err=est-ref;lo=g.ci_lo;hi=g.ci_hi
            r['n']=len(g)
            r['reference_mean'],r['reference_mcse'],r['reference_n']=moments(ref)
            r['estimate_mean'],r['estimate_mcse'],_=moments(est)
            r['bias'],r['bias_mcse'],_=moments(err)
            r['empirical_sd_estimate']=est.std(ddof=1)
            r['empirical_sd_error']=err.std(ddof=1)
            r['approx_mdd_80']=2.8*r['empirical_sd_estimate']
            r['approx_mdd_error_sd']=2.8*r['empirical_sd_error']
            r['reference_sign_positive_fraction']=(ref>0).mean()
            defined=g.interval_defined & lo.notna() & hi.notna() & ref.notna()
            correct=(g.call!=0)&((g.call>0)&(ref>0)|(g.call<0)&(ref<0))
            nonzero=ref.notna() & (ref!=0)
            props(r,'correct_decisive',correct[nonzero])
            if defined.any():
                props(r,'coverage_conditional',((lo<=ref)&(ref<=hi))[defined])
            if h['metric']=='sensitivity':
                if ref_target=='reference':
                    sa,sb=g.independent_detector_sensitivity,g.independent_cusum_sensitivity
                    ba,bb=g.test_burden_a,g.test_burden_b
                else:
                    sa,sb=g.split_detector_sensitivity,g.split_cusum_sensitivity
                    ba,bb=g.split_test_burden_a,g.split_test_burden_b
                np.testing.assert_allclose((sa-sb).to_numpy(),ref.to_numpy(),rtol=0,atol=1e-12)
                for field,v in [('detector_sensitivity',sa),('cusum_sensitivity',sb),('paired_sensitivity_diff',sa-sb),
                                ('detector_burden',ba),('cusum_burden',bb),('paired_burden_diff',ba-bb)]:
                    r[field],r[field+'_mcse'],r[field+'_n']=moments(v)
                np.testing.assert_allclose([r['reference_mean'],r['reference_mcse']],[r['paired_sensitivity_diff'],r['paired_sensitivity_diff_mcse']],rtol=0,atol=1e-12)
            frames.append(r)
result=pd.DataFrame(frames)
result.to_csv(a.out/'r2_r3_all_comparisons.csv',index=False)
# Reconcile all archived E6 comparison summaries to raw, preserving the same estimands.
arch=pd.read_csv(R/'e6_full/tables/decision_rates_full.csv',keep_default_na=False,na_values=[''])
keys=['stage']+CELL+['reference_target']
test=arch.merge(result,on=keys,suffixes=('_arch','_raw'),validate='one_to_one')
assert len(test)==len(arch)==798
for ac,raw in [('reference_mean','reference_mean'),('reference_mcse','reference_mcse'),('correct_decisive_rate','correct_decisive'),('coverage_conditional_rate','coverage_conditional'),('burden_gap_mean','paired_burden_diff'),('burden_gap_mcse','paired_burden_diff_mcse')]:
    lhs=test[ac+'_arch'] if ac+'_arch' in test else test[ac]
    rhs=test[raw+'_raw'] if raw+'_raw' in test else test[raw]
    np.testing.assert_allclose(lhs[~lhs.isna()],rhs[~lhs.isna()],rtol=1e-9,atol=1e-12)
# Main 10% comparison, both protocols, with reset CUSUM. Use all E5/E6, not sensitivity-only new reps.
main=result[(result.event_proportion==.1)&(result.stage!='E6_new200')&(result.strategy=='cv')&(result.reference_target=='reference')&((result.metric=='auroc')|((result.rule=='run')&(result.window=='study')))].copy()
assert len(main)==32,(len(main),main)
main.to_csv(a.out/'r3_fixed_prevalence_headline.csv',index=False)
panel=result[(result.stage=='E5_full')&result.scenario.str.startswith('core_')&(result.strategy=='cv')&(result.reference_target=='reference')&(result.metric=='sensitivity')&(result.rule.isin(['native','run']))&(result.window=='study')].copy()
panel.to_csv(a.out/'r2_monitoring_e5_headline.csv',index=False)
null=main[main.negative_control].copy(); null.to_csv(a.out/'r3_no_signal_headline.csv',index=False)
# Include the original native reset-each convention to align manuscript Table 3.
native=result[(result.event_proportion==.1)&(result.stage!='E6_new200')&(result.strategy=='cv')&(result.reference_target=='reference')&((result.metric=='auroc')|((result.rule=='native')&(result.window=='study')))].copy()
assert len(native)==32
native.to_csv(a.out/'r3_fixed_prevalence_native_headline.csv',index=False)
# Four-panel compact replacement (signal + separate no-signal counterpart).
# All MC interval bars represent simulation replication uncertainty, never clinical CIs.
COLORS=['#245b8c','#a54a25','#397b65','#835397']
LABELS={'hybrid-lr':'Hybrid − LR','lr-calendar':'LR − calendar','fitted':'Detector − CUSUM (fitted)','oof':'Detector − CUSUM (OOF)'}
plt.rcParams.update({'font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':7.5,'pdf.fonttype':42})
for convention, df in [('run',main),('native',native)]:
  for negative,name in [(False,'signal'),(True,'no_signal')]:
    x=df[df.negative_control==negative]
    series=[]
    for i,namekey in enumerate(['hybrid-lr','lr-calendar','fitted','oof']):
        s=x[(x.pair==namekey) if i<2 else (x.protocol==namekey)].sort_values('K')
        assert s.K.tolist()==[20,40,80,160]
        series.append(s)
    fig,axs=plt.subplots(2,2,figsize=(7.4,6.1),layout='constrained')
    axA,axB,axC,axD=axs.flat
    for i,s in enumerate(series):
        c=COLORS[i]; lab=LABELS[['hybrid-lr','lr-calendar','fitted','oof'][i]]
        effect=axA if i<2 else axC
        # Plot signed reference means with two MCSE error bars; a dashed line and symmetric
        # light dotted line indicate the positive/negative approximation to detectable effect.
        effect.errorbar(s.K,s.reference_mean,yerr=1.96*s.reference_mcse,
                        color=c,marker='o' if i%2==0 else '^',lw=1.5,markersize=3.5,capsize=2,label=lab)
        effect.plot(s.K,s.approx_mdd_80,color=c,ls='--',lw=1)
        effect.plot(s.K,-s.approx_mdd_80,color=c,ls='--',lw=1)
        axB.errorbar(s.K,s.correct_decisive,yerr=[s.correct_decisive-s.correct_decisive_lo,s.correct_decisive_hi-s.correct_decisive],
                     color=c,marker='o' if i%2==0 else '^',markersize=3.5,lw=1.5,capsize=2,label=lab)
        if i>=2:
            axD.errorbar(s.K,s.paired_burden_diff,yerr=1.96*s.paired_burden_diff_mcse,
                         color=c,marker='o' if i%2==0 else '^',markersize=3.5,lw=1.5,capsize=2,label=lab)
    for ax in axs.flat:
        ax.set_xscale('log',base=2);ax.set_xticks([20,40,80,160],labels=['20','40','80','160']);ax.set_xlabel('Event patients (K)');ax.grid(axis='y',alpha=.17);ax.axhline(0,color='#636363',lw=.7)
    axA.set_title('A   Reference AUROC differences',loc='left');axA.set_ylabel('AUROC difference')
    axC.set_title('C   Reference sensitivity differences',loc='left');axC.set_ylabel('Sensitivity difference')
    axB.set_title('B   Correct and decisive comparisons',loc='left');axB.set_ylabel('Proportion of replicates');axB.set_ylim(-.03,1.02);axB.yaxis.set_major_formatter(PercentFormatter(1))
    axD.set_title('D   Paired difference in realised burden',loc='left');axD.set_ylabel('Episodes per patient-year')
    # Label dashed sign-symmetric lines inline as study-level approximate detectable effect.
    axA.legend(loc='best',frameon=False);axC.legend(loc='best',frameon=False)
    axD.legend(loc='best',frameon=False)
    fig.savefig(a.out/f'r3_fixed_prevalence_{name}{"_native" if convention=="native" else ""}.pdf',bbox_inches='tight')
    plt.close(fig)
print('Recomputed',len(result),'reporting cells and reconciled all',len(test),'archived E6 reporting rows.')
print(main[['stage','scenario','pair','protocol','n','reference_mean','reference_mcse','empirical_sd_estimate','approx_mdd_80','correct_decisive','paired_burden_diff','paired_burden_diff_mcse']].to_string(index=False,float_format=lambda f:f'{f:.5f}'))

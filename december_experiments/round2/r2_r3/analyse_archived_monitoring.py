"""Original archived paired robustness and exploratory AMOC interpolation. No fits.
Run python analyse_archived_monitoring.py --repo PATH --experiments PATH/december_experiments --out PATH.
"""
from pathlib import Path
import argparse,re
import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import yaml
from math import sqrt
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,required=True);p.add_argument('--experiments',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
cfg=yaml.safe_load((a.repo/'configs/grid.yaml').read_text());methods=['cusum','lr','hybrid','lgbm'];targets=[.1,.25,.5,1]
amoc_labels=['amoc@0.1','amoc@0.25','amoc@0.5','amoc@1','amoc@2','amoc@4']
rows=[]; curves=[];interps=[]
def moments(x):
    x=np.asarray(x,float); x=x[np.isfinite(x)];n=len(x)
    if n==0:return np.nan,np.nan,0
    return x.mean(),x.std(ddof=1)/sqrt(n) if n>1 else np.nan,n
def status(x,se):return 'higher' if x>2*se else 'lower' if x< -2*se else 'within 2 MCSE'
def interpolate(x,y,target):
    good=np.isfinite(x)&np.isfinite(y);x=x[good];y=y[good]
    if len(x)<2:return None
    s=pd.DataFrame({'x':x,'y':y}).groupby('x',sort=True).y.mean()
    if s.index.min()>target or s.index.max()<target:return None
    return np.interp(target,s.index.to_numpy(),s.to_numpy())

for s in cfg['scenarios']:
    name=s['name'];n=s.get('n_sim',cfg['defaults']['n_sim'])
    fs=sorted((a.repo/'results/full/raw'/name).glob('rep_*.parquet'))
    assert len(fs)==n,(name,len(fs),n)
    d=ds.dataset([str(f) for f in fs],format='parquet').to_table(columns=['rep','method','strategy','metric','value','true_alt'],
        filter=(ds.field('horizon')==30)&ds.field('method').isin(methods)&ds.field('strategy').isin(['mon_true']+amoc_labels)&ds.field('metric').isin(['sens','fa_py','burden_py'])).to_pandas()
    assert not d.duplicated(['rep','method','strategy','metric']).any()
    assert d.rep.nunique()==n
    nom=d[d.strategy=='mon_true']; cp=nom.pivot(index='rep',columns=['method','metric'],values=['value','true_alt'])
    base=dict(scenario=name,family=s['block'],N=s.get('overrides',{}).get('cohort',{}).get('n_patients',200),K=s['overrides']['cohort']['n_events'])
    for window,col in [('prodrome_locked','value'),('study','true_alt')]:
        for m in methods:
            if m=='cusum':continue
            r={**base,'comparison':m,'window':window,'episode_rule':'native reset-each CUSUM; run-grouped score threshold','n_replicates':n}
            for metric in ['sens','fa_py','burden_py']:
                ca=cp[col,'cusum',metric];cb=cp[col,m,metric]
                for key,v in [(f'cusum_{metric}',ca),(f'comparison_{metric}',cb),(f'paired_{metric}_diff',ca-cb)]:
                    r[key],r[key+'_mcse'],r[key+'_n']=moments(v)
            r['direction']=status(r['paired_sens_diff'],r['paired_sens_diff_mcse'])
            rows.append(r)
    # AMOC: arrays by replicate and calibrated target, interpolate on observed total burden per replicate.
    q=d[d.strategy!='mon_true']
    piv=q.pivot(index='rep',columns=['method','metric','strategy'],values=['value','true_alt']).sort_index().sort_index(axis=1)
    for window,col in [('prodrome_locked','value'),('study','true_alt')]:
        est={}
        for m in methods:
            X=piv[col,m,'burden_py'][amoc_labels].to_numpy();Y=piv[col,m,'sens'][amoc_labels].to_numpy()
            # Six-point monotone-X piecewise linear interpolation, vectorised rows via sorting.
            xx=np.sort(X,axis=1)
            j=np.argsort(X,axis=1); yy=np.take_along_axis(Y,j,axis=1)
            for target in targets:
                vals=np.full(n,np.nan)
                # handle exact equality: aggregate duplicated burden points
                exact=(xx==target)&np.isfinite(yy)
                count=exact.sum(axis=1);eg=count>0
                vals[eg]=np.where(exact,yy,0).sum(axis=1)[eg]/count[eg]
                # Bracket target; aggregate duplicates at bounding burden.
                quality=np.isfinite(xx)&np.isfinite(yy)
                lower=np.where((xx<target)&quality,xx,-np.inf).max(axis=1)
                upper=np.where((xx>target)&quality,xx,np.inf).min(axis=1)
                valid=~eg&np.isfinite(lower)&np.isfinite(upper)
                if valid.any():
                    ml=(xx==lower[:,None])&quality;mu=(xx==upper[:,None])&quality
                    lv=np.where(ml,yy,0).sum(axis=1)[valid]/ml.sum(axis=1)[valid]
                    uv=np.where(mu,yy,0).sum(axis=1)[valid]/mu.sum(axis=1)[valid]
                    vals[valid]=lv+(uv-lv)*(target-lower[valid])/(upper[valid]-lower[valid])
                # spot check vectorization against slow formula on fixed first/last rows
                for k in sorted(set([0,min(11,n-1),n-1])):
                    check=interpolate(X[k],Y[k],target)
                    np.testing.assert_allclose(vals[k],np.nan if check is None else check,atol=1e-12,rtol=0,equal_nan=True)
                est[(m,target)]=vals
        for target in targets:
            for m in methods:
                if m=='cusum':continue
                x=est[('cusum',target)];y=est[(m,target)];valid=np.isfinite(x)&np.isfinite(y)
                r={**base,'comparison':m,'window':window,'realized_burden_target':target,'n_replicates':n,'paired_n':int(valid.sum()),'paired_fraction':valid.mean(),'cusum_supported_n':int(np.isfinite(x).sum()),'comparison_supported_n':int(np.isfinite(y).sum())}
                for key,v in [('cusum_sensitivity',x[valid]),('comparison_sensitivity',y[valid]),('paired_sensitivity_diff',x[valid]-y[valid])]:
                    r[key],r[key+'_mcse'],_=moments(v)
                r['direction']=status(r['paired_sensitivity_diff'],r['paired_sensitivity_diff_mcse']) if r['paired_n']>1 else 'insufficient_support'
                interps.append(r)
    print(name,n,flush=True)

d=pd.DataFrame(rows);assert d.shape[0]==300
d.to_csv(a.out/'r2_original_native_paired.csv',index=False)
amoc=pd.DataFrame(interps);assert amoc.shape[0]==1200
amoc.to_csv(a.out/'r2_original_amoc_matched.csv',index=False)
# Compare to original archived paired differences and MCSE to validate raw extraction.
prior=pd.read_csv(a.experiments/'analysis/phase4/archived_robustness_cells.csv')
monitor=prior[prior.claim.str.startswith('CUSUM exceeds')].copy()
monitor['comparison']=monitor.claim.str.split().str[2]
new=monitor.merge(d[d.window=='prodrome_locked'],on=['scenario','comparison'],validate='one_to_one')
assert len(new)==150
np.testing.assert_allclose(new.mean_signed_difference,new.paired_sens_diff,rtol=1e-9,atol=1e-12)
np.testing.assert_allclose(new.mcse,new.paired_sens_diff_mcse,rtol=1e-9,atol=1e-12)
# Replace only monitoring direction statuses and update notes incl both burden types.
key=prior.claim.str.startswith('CUSUM exceeds')
revised=prior.copy()
for i in revised[key].index:
    old=revised.loc[i];q=d[(d.scenario==old.scenario)&(d.comparison==old.claim.split()[2])&(d.window=='prodrome_locked')].iloc[0]
    revised.loc[i,'status']={'higher':'holds','lower':'reverses','within 2 MCSE':'within 2 MCSE'}[q.direction]
    revised.loc[i,'notes']=(f"native reset-each CUSUM; paired CUSUM minus comparison: total burden {q.paired_burden_py_diff:.6f} (MCSE {q.paired_burden_py_diff_mcse:.6f}); false alarms {q.paired_fa_py_diff:.6f} (MCSE {q.paired_fa_py_diff_mcse:.6f}); no burden screen")
assert len(revised)==650
revised.to_csv(a.out/'r2_robustness_cells.csv',index=False)
summary=revised.groupby(['claim','status']).size().unstack(fill_value=0)
summary.to_csv(a.out/'r2_robustness_overview.csv')
fam=revised.groupby(['claim','family','status']).size().unstack(fill_value=0)
fam.to_csv(a.out/'r2_robustness_by_family.csv')
# Readable compact symbol map, omit counts (available in supporting CSV).
names=list(dict.fromkeys(revised.claim));family=list(dict.fromkeys(revised.family))
labels={'oat_prodrome':'Prodrome','oat_signal':'Signal','oat_noise':'Noise','oat_missing':'Missing','oat_frequency':'Frequency','n_fixed_events':'Fixed K','n_fixed_prevalence':'Fixed prev.','realism_ipv':'IPV','realism_excursion':'Excursion','realism_retest':'Retest','realism_subclinical':'Subclinical','bracket_easy':'Easy','bracket_hard':'Hard','control_null_signal':'No signal','core':'Core'}
clabel={'holds':0,'reverses':1,'within 2 MCSE':2}
colors=['#c4ddce','#eed0d0','#f7e7b9','#d7e0eb'];cmap=ListedColormap(colors)
grid=np.zeros((len(names),len(family)));marks={0:'+',1:'−',2:'≈',3:'·'}
for i,c in enumerate(names):
 for j,f in enumerate(family):
    q=revised[(revised.claim==c)&(revised.family==f)].status.value_counts()
    vals=[int(q.get(x,0)) for x in clabel]
    assert sum(vals)>0
    grid[i,j]=next(k for k,v in enumerate(vals) if v) if sum(v>0 for v in vals)==1 else 3
labelsrow=[
    n.replace('reference ','').replace('positive apparent AUROC optimism','apparent AUROC optimism > 0').replace('CV reduces absolute AUROC error vs apparent','CV reduces absolute AUROC error').replace('pooled CV coverage below 95%','CV coverage <95%').replace('lr','LR').replace('lgbm','LightGBM').replace(' (native)','').replace(' exceeds ',' > ').replace('Calendar','Calendar')
    for n in names]
fig,ax=plt.subplots(figsize=(10.2,5.1))
ax.imshow(grid,cmap=cmap,vmin=0,vmax=3,aspect='auto')
ax.set_xticks(np.arange(len(family)),[labels.get(x,x) for x in family],rotation=43,ha='right',fontsize=10)
ax.set_yticks(np.arange(len(names)),labelsrow,fontsize=10)
for (i,j),v in np.ndenumerate(grid):ax.text(j,i,marks[int(v)],ha='center',va='center',fontsize=12,color='#26323b')
ax.set_xticks(np.arange(-.5,len(family),1),minor=True);ax.set_yticks(np.arange(-.5,len(names),1),minor=True);ax.grid(which='minor',color='white',linewidth=1.3);ax.tick_params(which='minor',bottom=False,left=False)
for sp in ax.spines.values():sp.set_visible(False)
fig.legend(handles=[Patch(facecolor=c,label=f"{m} {l}") for c,m,l in zip(colors,['+','−','≈','·'],['All higher / holds','All lower / reverses','All within 2 MCSE','Mixed directions'])],loc='lower center',bbox_to_anchor=(.64,.01),ncol=2,frameon=False,fontsize=10)
fig.subplots_adjust(left=.31,bottom=.28,right=.99,top=.98)
fig.savefig(a.out/'r2_robustness_map.pdf',bbox_inches='tight');plt.close(fig)
print(summary.to_string())
print('\nProdrome monitoring summaries:')
for m,q in d[d.window=='prodrome_locked'].groupby('comparison'):
 print(m,q.direction.value_counts().to_dict(),'higher sensitivity and no excess realised total burden',sum((q.direction=='higher')&(q.paired_burden_py_diff<=0)),'higher sens and no excess realised FA burden',sum((q.direction=='higher')&(q.paired_fa_py_diff<=0)))
print('\nCore matched burden (prodrome, 0.5):')
print(amoc[(amoc.scenario.str.startswith('core_'))&(amoc.window=='prodrome_locked')&(amoc.realized_burden_target==.5)][['scenario','comparison','n_replicates','paired_n','paired_sensitivity_diff','paired_sensitivity_diff_mcse']].to_string(index=False))

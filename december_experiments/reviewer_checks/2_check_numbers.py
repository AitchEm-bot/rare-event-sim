"""Step 2. Recompute the draft's numbers that come from runs in the repository.
Run from the repository root after step 1:  python 2_check_numbers.py OUT
"""
import sys, glob, json, os
import numpy as np, pandas as pd


# ==================== Table 2, calendar-vs-LR shares, AUROC-vs-AP top method
print("\n##### Table 2, calendar-vs-LR shares, AUROC-vs-AP top method")
import pandas as pd, numpy as np, sys, glob, os
S=sys.argv[1]; pd.set_option('display.width',200)
fs=sorted(glob.glob(f'{S}/sel/full__*.parquet'))
D=pd.concat([pd.read_parquet(f) for f in fs]); L=D[(D.horizon==30)]
se=lambda x: x.std(ddof=1)/np.sqrt(x.notna().sum())
T=L[(L.strategy=='true')&L.metric.isin(['auroc','auprc','prevalence'])]
print('metrics in true:',T.metric.unique(), 'prev strategies', L[L.metric=='prevalence'].strategy.unique(), L[L.metric=='prevalence'].method.unique())
W={m:T[T.metric==m].pivot_table(index=['scenario','rep'],columns='method',values='value') for m in ('auroc','auprc')}
prev=L[(L.metric=='prevalence')].groupby(['scenario','strategy']).value.mean().unstack()
print(prev.loc[[f'core_K{k}' for k in (5,10,20,40)]])
print('=== Table 2')
sub=L[L.metric=='auroc']
for k in (5,10,20,40):
    sc=f'core_K{k}'
    for m in ('calendar','lr','lgbm','hybrid','cusum','rcv'):
        a=W['auroc'].loc[sc][m]; p=W['auprc'].loc[sc][m]; r=[]
        for st in ('apparent','cv'):
            x=sub[(sub.scenario==sc)&(sub.method==m)&(sub.strategy==st)]; e=x.value-x.true; r.append(f'{e.mean():+.3f} ({se(e):.3f})')
        print(k,m,f'{a.mean():.3f} AP {p.mean()*1e3:.2f}',r)
print('=== calendar > LR share')
for k in (5,10,20,40):
    w=W['auroc'].loc[f'core_K{k}']; q=W['auprc'].loc[f'core_K{k}']
    print(k,round((w.calendar>w.lr).mean()*100,1),'AP',round((q.calendar>q.lr).mean()*100,1),'| hybrid-LR AP diff',(q.hybrid-q.lr).mean(),se(q.hybrid-q.lr),'| LR-cal AP',(q.lr-q.calendar).mean(),se(q.lr-q.calendar),'| AUROC hyb-lr',round((w.hybrid-w.lr).mean(),4),'lr-cal',round((w.lr-w.calendar).mean(),4),'sd',round((w.lr-w.calendar).std(),4))
print('=== top method AUROC vs AP over 50 scenarios')
n=0;rows=[]
for sc in W['auroc'].index.levels[0]:
    a=W['auroc'].loc[sc]; p=W['auprc'].loc[sc]; ta=a.mean().idxmax(); tp=p.mean().idxmax()
    if ta!=tp:
        dA=a[ta]-a[tp]; dP=p[tp]-p[ta]
        rows.append((sc,ta,tp,dA.mean(),dA.mean()/se(dA) if se(dA)>0 else np.inf,dP.mean(),dP.mean()/se(dP) if se(dP)>0 else np.inf))
R=pd.DataFrame(rows,columns='sc topA topP dA zA dP zP'.split()); print(len(R),'of',len(W['auroc'].index.levels[0])); 
print('both beyond 1.96 MCSE:',((R.zA>1.96)&(R.zP>1.96)).sum(),' AP only n.s.:',(R.zP<=1.96).sum(),' AUROC n.s.:',(R.zA<=1.96).sum()); print(R.groupby(['topA','topP']).size()); print(R.round(5).to_string())



# ==================== Detector vs CUSUM, negative control, coverage, RMSE
print("\n##### Detector vs CUSUM, negative control, coverage, RMSE")
import pandas as pd, numpy as np, sys
S=sys.argv[1]; pd.set_option('display.width',220)
se=lambda x: x.std(ddof=1)/np.sqrt(x.notna().sum())
print('=== E5 Table 3B cross-check: lr_d14 (OOF threshold, run episodes) and CUSUM run rule; first 500 reps')
for k in (5,10,20,40):
    r=pd.read_parquet(f'{S}/sel/review__core_K{k}.parquet'); h=pd.read_parquet(f'{S}/sel/harmonised__core_K{k}.parquet')
    d=r[(r.method=='lr_d14')&(r.strategy=='mon_true')].set_index(['rep','metric']); c=h[(h.method=='cusum')&(h.strategy=='run@0.5')].set_index(['rep','metric'])
    for nm,n in (('reps<=500',500),('all',10**6)):
        g=lambda x,m,col: x.xs(m,level='metric')[col].loc[lambda s:s.index<=n]
        ds_,cs=g(d,'sens','true_alt'),g(c,'sens','true_alt'); dp,cp=g(d,'sens','value'),g(c,'sens','value')
        db,cb=g(d,'burden_py','value'),g(c,'burden_py','value'); D1=(ds_-cs).dropna(); D2=(dp-cp).dropna()
        print(k,nm,len(D1),f'STUDY det {ds_.mean():.3f} cus {cs.mean():.3f} diff {D1.mean():+.3f} ({se(D1):.3f}) | PRODROME det {dp.mean():.3f} cus {cp.mean():.3f} diff {D2.mean():+.3f} ({se(D2):.3f}) | burden det {db.mean():.3f} cus {cb.mean():.3f} sd {db.std():.3f}/{cb.std():.3f} | per-rep both in band {((db.between(.45,.58))&(cb.between(.49,.51))).mean():.3f} cus in band {cb.between(.49,.51).mean():.3f}')
print('=== negative control sens (true window)')
for sc in ('nullsignal_K5','nullsignal_K20'):
    f=pd.read_parquet(f'{S}/sel/full__{sc}.parquet'); x=f[(f.strategy=='mon_true')&(f.metric=='sens')].groupby('method').value.mean().round(3); print(sc,x.to_dict())
print('=== main sens');
for k in (5,10,20,40):
    f=pd.read_parquet(f'{S}/sel/full__core_K{k}.parquet'); x=f[(f.horizon==30)&(f.strategy=='mon_true')&(f.metric=='sens')].groupby('method').value.mean().round(3); print(k,x.to_dict())
import glob
fs=sorted(glob.glob(f'{S}/sel/full__*.parquet')); D=pd.concat([pd.read_parquet(f) for f in fs]); D=D[(D.horizon==30)&(D.metric=='auroc')]
print('=== CV reduces abs error; coverage; apparent optimism, 50 scenarios')
P=D[D.strategy.isin(['apparent','cv'])].copy(); P['err']=P.value-P.true; P['cov']=((P.true>=P.ci_lo)&(P.true<=P.ci_hi)).where(P.ci_lo.notna()).astype(float)
for m in ('lr','lgbm'):
    q=P[P.method==m]; E=q.pivot_table(index=['scenario','rep'],columns='strategy',values='err')
    d=(E.cv.abs()-E.apparent.abs()).groupby('scenario').agg(['mean',se]); o=E.apparent.groupby('scenario').agg(['mean',se]); c=q[q.strategy=='cv'].groupby('scenario')['cov'].agg(['mean','count']); mc=np.sqrt(c['mean']*(1-c['mean'])/c['count'])
    print(m,'CV reduces:',(d['mean']<-2*d.se).sum() if 'se' in d else (d.iloc[:,0]<-2*d.iloc[:,1]).sum(),'n.s.',(d.iloc[:,0].abs()<=2*d.iloc[:,1]).sum(),d.index[d.iloc[:,0].abs()<=2*d.iloc[:,1]].tolist(),'| apparent>2se',(o.iloc[:,0]>2*o.iloc[:,1]).sum(),'| CV cov below:',((.95-c['mean'])>2*mc).sum(), 'min/max cov',c['mean'].min().round(3),c['mean'].max().round(3))
print('=== RMSE at K5 and LR CV quantiles')
Z=D[(D.scenario=='core_K5')&D.method.isin(['lr','lgbm','hybrid'])&D.true.notna()].copy(); Z['e']=Z.value-Z.true; print(Z.groupby(['method','strategy']).e.apply(lambda e:np.sqrt((e**2).mean())).unstack().round(3).to_string())
for k in (5,40): q=D[(D.scenario==f'core_K{k}')&(D.method=='lr')&(D.strategy=='cv')].value; print(k,q.quantile([.025,.975]).round(3).tolist())



# ==================== Table 3B CUSUM against each archived episode rule
print("\n##### Table 3B CUSUM against each archived episode rule")
import pandas as pd, numpy as np, sys
S=sys.argv[1]; se=lambda x: x.std(ddof=1)/np.sqrt(x.notna().sum())
draft={5:(.337,.514),10:(.326,.498),20:(.318,.493),40:(.328,.507)}
for k in (5,10,20,40):
    h=pd.read_parquet(f'{S}/sel/harmonised__core_K{k}.parquet'); h=h[(h.method=='cusum')]
    out=[]
    for r in ('native','run','refr30'):
        x=h[h.strategy==f'{r}@0.5']; s=x[x.metric=='sens']; b=x[x.metric=='burden_py']; out.append(f"{r}: study {s.true_alt.mean():.3f} prod {s.value.mean():.3f} burden {b.value.mean():.3f} ({se(b.value):.4f})")
    print(k,'DRAFT 3B study %.3f burden %.3f |'%draft[k],' | '.join(out))



# ==================== CUSUM vs supervised in 50 scenarios, always-calendar regret, timing
print("\n##### CUSUM vs supervised in 50 scenarios, always-calendar regret, timing")
import pandas as pd, numpy as np, sys, glob, json
S=sys.argv[1]; se=lambda x: x.std(ddof=1)/np.sqrt(x.notna().sum())
fs=sorted(glob.glob(f'{S}/sel/full__*.parquet')); res=[]
for f in fs:
    d=pd.read_parquet(f); d=d[(d.horizon==30)&(d.strategy=='mon_true')]; s=d[d.metric=='sens'].pivot(index='rep',columns='method',values='value'); b=d[d.metric=='burden_py'].pivot(index='rep',columns='method',values='value'); fa=d[d.metric=='fa_py'].pivot(index='rep',columns='method',values='value')
    r={'sc':d.scenario.iloc[0],'cus_burden':b.cusum.mean(),'cus_fa':fa.cusum.mean()}
    for m in ('lr','hybrid','lgbm'):
        x=s.cusum-s[m]; r[m+'_d']=x.mean(); r[m+'_z']=x.mean()/se(x); y=b.cusum-b[m]; r[m+'_bd']=y.mean()
    res.append(r)
R=pd.DataFrame(res); 
for m in ('lr','hybrid','lgbm'): print(m,'CUSUM higher',(R[m+'_z']>2).sum(),'lower',(R[m+'_z']<-2).sum(),'n.s.',(R[m+'_z'].abs()<=2).sum(),'| higher sens AND not higher burden',((R[m+'_z']>2)&(R[m+'_bd']<=0)).sum(),'of', (R[m+'_z']>2).sum())
print('CUSUM mean burden within 0.49-0.51 in',R.cus_burden.between(.49,.51).sum(),'of 50; range',R.cus_burden.min().round(3),R.cus_burden.max().round(3))
print(R[R.lr_z<=2][['sc','lr_d','lr_z','lr_bd']].round(3).to_string())
print('=== abstention vs always calendar (LR vs calendar, pooled CV)')
for k in (5,10,20,40):
    d=pd.read_parquet(f'{S}/sel/full__core_K{k}.parquet'); d=d[(d.horizon==30)&(d.metric=='auroc')]; t=d[d.strategy=='true'].pivot(index='rep',columns='method',values='value'); c=d[d.strategy=='cv'].pivot(index='rep',columns='method',values='value')
    best=t[['lr','calendar']].max(axis=1); pick=np.where(c.lr>c.calendar,t.lr,t.calendar); rp=(best-pick); ra=best-t.calendar; print(k,'regret point',round(rp.mean(),4),'always-calendar',round(ra.mean(),4),'reduction',round((rp-ra).mean(),4),'| LR picked',round((c.lr>c.calendar).mean(),3))
print('=== ts auroc and timing'); 
for k in (5,10,20,40):
    d=pd.read_parquet(f'{S}/sel/review__core_K{k}.parquet'); d=d[(d.horizon==30)&(d.metric=='auroc_ts')&(d.strategy=='true')]; print(k,d.groupby('method').value.mean().round(3).to_dict())
for sc in ('timing50_K5','timing50_K20','timing50_K40','timingflat_K5','timingflat_K20','timingflat_K40'):
    d=pd.read_parquet(f'{S}/sel/review__{sc}.parquet'); d=d[(d.horizon==30)&(d.metric=='auroc')&(d.strategy=='true')]; print(sc,d.groupby('method').value.mean().round(3)[['calendar','lr']].to_dict())



# ==================== Detector vs CUSUM without signal; LR precision by K
print("\n##### Detector vs CUSUM without signal; LR precision by K")
import pandas as pd, numpy as np, sys
S=sys.argv[1]; se=lambda x: x.std(ddof=1)/np.sqrt(x.notna().sum())
for sc in ('nullsignal_K20','nullsignal_K40'):
    d=pd.read_parquet(f'{S}/sel/review__{sc}.parquet'); s=d[(d.strategy=='mon_true')&(d.metric=='sens')]
    a=s.pivot(index='rep',columns='method',values='true_alt'); b=s.pivot(index='rep',columns='method',values='value'); print(sc,len(a),f"lr_d14-cusum study {(a.lr_d14-a.cusum).mean():+.3f} ({se(a.lr_d14-a.cusum):.3f}) prodrome {(b.lr_d14-b.cusum).mean():+.3f}; study sens det {a.lr_d14.mean():.3f} cusum {a.cusum.mean():.3f}")
    t=d[(d.horizon==30)&(d.strategy=='true')&(d.metric=='auroc')].pivot(index='rep',columns='method',values='value'); print('   AUROC hyb-lr',round((t.hybrid-t.lr).mean(),4),'lr-cal',round((t.lr-t.calendar).mean(),4))
print('K | LR CV: SD of error, RMSE, pooled-CV coverage, split coverage, fold coverage')
for k in (5,10,20,40):
    d=pd.read_parquet(f'{S}/sel/full__core_K{k}.parquet'); d=d[(d.horizon==30)&(d.metric=='auroc')&(d.method=='lr')]; o=[k]
    for st in ('cv','split','cv_fold'):
        x=d[d.strategy==st]; e=x.value-x.true; c=((x.true>=x.ci_lo)&(x.true<=x.ci_hi))[x.ci_lo.notna()].mean(); o+= [st,round(e.std(),3),round(np.sqrt((e**2).mean()),3),round(c,3)]
    print(o)


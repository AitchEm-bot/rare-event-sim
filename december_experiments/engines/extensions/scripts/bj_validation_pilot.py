"""Small paired pilot of more regularised LGBM and patient-bootstrap .632+; NCV on patient Brier."""
from pathlib import Path
import sys,argparse,json,hashlib,time,traceback
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from restest import config as C,metrics as M
from restest.data import test_bundle,dev_cohort,make_bundle
from restest.methods import LR,LGBM
from restest.models import tune_and_fit,make_lgbm,patient_folds
from restest.runner import write_atomic
H=30;B=30;REPS=5;R=3
class Expanded(LGBM):
 name='lgbm_expanded'
 def fit(self,dev,H,inst_idx,pat_mask,rng):
  inst=dev.lm[H];mc=dev.cfg['models']['lgbm'];seed=int(rng.integers(0,2**31-1))
  grid=list(mc['grid'])+[{ 'num_leaves':2,'n_estimators':n,'regularized':True} for n in (20,50)]
  def factory(p):
   opts={**mc,**({'min_child_samples':100,'reg_lambda':10.} if p.get('regularized') else {})}
   return make_lgbm(p,opts,seed)
  model,best=tune_and_fit(factory,grid,inst.X[inst_idx],inst.label[inst_idx],np.ones(len(inst_idx)),inst.pat[inst_idx],dev.cohort.event,int(dev.cfg['validation']['inner_folds']),rng)
  return {'model':model,'params':best}
def rng(k,rep,kind):return np.random.default_rng(np.random.SeedSequence([20261223,k,rep,kind]))
def fit(m,d,pm,rr,idx=None):
 if idx is None:idx=np.flatnonzero(pm[d.lm[H].pat])
 return m.fit(d,H,idx,pm,rr)
def patient_brier(d,p,idx):
 inst=d.lm[H];pats=inst.pat[idx];n=d.cohort.n
 cnt=np.bincount(pats,minlength=n)
 loss=np.bincount(pats,weights=(inst.label[idx]-p)**2,minlength=n)
 out=np.full(n,np.nan);np.divide(loss,cnt,out=out,where=cnt>0)
 return out
def plus632(app,oob):
 if not np.isfinite(app) or not np.isfinite(oob):return np.nan,np.nan,np.nan
 q=max(.5,oob)
 r=0. if app<=.5 or q>=app else np.clip((app-q)/(app-.5),0,1)
 w=.632/(1-.368*r)
 return (1-w)*app+w*q,r,w
def bootstrap632(m,d,k,rep,app):
 inst=d.lm[H];n=d.cohort.n;rr=rng(k,rep,30);rows=[np.flatnonzero(inst.pat==p) for p in range(n)];out=[];nbad=0;ntrain=0
 for b in range(B):
  pats=rr.integers(0,n,n);pm=np.zeros(n,bool);pm[pats]=True
  ii=np.flatnonzero(~pm[inst.pat]);jj=np.concatenate([rows[p] for p in pats])
  if len(ii)==0 or len(jj)==0 or np.unique(inst.label[ii]).size<2:nbad+=1;continue
  if np.unique(inst.label[jj]).size<2:ntrain+=1
  st=fit(m,d,pm,rng(k,rep,100+b),jj)
  a=M.auroc(inst.label[ii],m.predict_lm(st,d,H,ii))
  if np.isfinite(a):out.append(a)
  else:nbad+=1
 oob=float(np.mean(out)) if out else np.nan;v,r,w=plus632(app,oob)
 return dict(boot_defined=len(out),boot_undefined=nbad,boot_one_class_train=ntrain,oob_auc=oob,auc632=.368*app+.632*oob,auc632plus=v,relative_overfit=r,weight632plus=w)
def ncv(m,d,t,k,rep,final):
 inst=d.lm[H];n=d.cohort.n;eligible=np.unique(inst.pat);A=[];V=[];ins=[];outs=[];ses=[]
 for r in range(R):
  rr=rng(k,rep,200+r);p=rr.permutation(eligible);fp=np.full(n,-1,int);fp[p]=np.arange(len(p))%5
  outer={};pairs={}
  for a in range(5):
   mask=(fp>=0)&(fp!=a);idx=np.flatnonzero(fp[inst.pat]==a)
   st=fit(m,d,mask,rng(k,rep,300+r*50+a))
   outer[a]=patient_brier(d,m.predict_lm(st,d,H,idx),idx)[fp==a]
  for a in range(5):
   for b in range(a+1,5):
    mask=(fp>=0)&(fp!=a)&(fp!=b);idx=np.flatnonzero(np.isin(fp[inst.pat],[a,b]))
    st=fit(m,d,mask,rng(k,rep,500+r*50+a*5+b))
    loss=patient_brier(d,m.predict_lm(st,d,H,idx),idx)
    pairs[a,b]=loss[fp==b];pairs[b,a]=loss[fp==a]
  for a in range(5):
   il=np.concatenate([pairs[a,b] for b in range(5) if a!=b]);ol=outer[a]
   A.append((il.mean()-ol.mean())**2);V.append(ol.var(ddof=1)/len(ol));ins.extend(il)
  pooled=np.concatenate(list(outer.values()));outs.extend(pooled);ses.append(pooled.var(ddof=1)/len(pooled))
 raw=.8*(np.mean(A)-np.mean(V));se2=float(np.mean(ses));mse=float(np.clip(raw,se2,5*se2))
 center=float(np.mean(ins));cv=float(np.mean(outs));half=1.96*np.sqrt(mse);naive=1.96*np.sqrt(se2)
 ti=np.arange(len(t.lm[H]));truth=patient_brier(t,m.predict_lm(final,t,H),ti);ok=np.isfinite(truth);truth=float(np.average(truth[ok],weights=t.cohort.weight[ok]))
 return dict(ncv_patient_brier=center,ncv_mse_unclipped=raw,ncv_mse=mse,ncv_lo=center-half,ncv_hi=center+half,ncv_covered=int(center-half<=truth<=center+half),patient_cv_brier=cv,naive_lo=cv-naive,naive_hi=cv+naive,naive_covered=int(cv-naive<=truth<=cv+naive),test_patient_brier=truth,ncv_patients=len(eligible))
def run(k,rep,cfg,t):
 d=make_bundle(dev_cohort(cfg,rep),cfg);inst=d.lm[H];ti=t.lm[H];n=d.cohort.n
 fp=patient_folds(np.arange(n),d.cohort.event,5,rng(k,rep,1));res=[]
 for m in (LR(),LGBM(),Expanded()):
  st=fit(m,d,np.ones(n,bool),rng(k,rep,2));app=m.predict_lm(st,d,H);test=m.predict_lm(st,t,H)
  oof=np.full(len(inst),np.nan)
  for f in range(5):
   pm=fp!=f;ii=np.flatnonzero(~pm[inst.pat]);foldst=fit(m,d,pm,rng(k,rep,10+f));oof[ii]=m.predict_lm(foldst,d,H,ii)
  assert np.isfinite(oof).all()
  row=dict(K=k,rep=rep,method=m.name,params=json.dumps(st.get('params')),app_auc=M.auroc(inst.label,app),test_auc=M.auroc(ti.label,test,ti.weight),cv_auc=M.auroc(inst.label,oof),app_ap=M.auprc(inst.label,app),test_ap=M.auprc(ti.label,test,ti.weight),cv_ap=M.auprc(inst.label,oof))
  if m.name!='lgbm_expanded':row.update(bootstrap632(m,d,k,rep,row['app_auc']))
  if m.name=='lr':row.update(ncv(m,d,t,k,rep,st))
  res.append(row)
 return pd.DataFrame(res)
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--resume',action='store_true');p.add_argument('--smoke',action='store_true');a=p.parse_args()
 a.out.mkdir(parents=True,exist_ok=True);spec={'B':B,'R':R,'reps':REPS,'smoke':a.smoke,'sha256':{str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest() for f in list(sorted((ROOT/'src/restest').glob('*.py')))+[Path(__file__).resolve(),ROOT/'configs/base.yaml']}}
 s=a.out/'run_spec.json'
 if s.exists():assert a.resume and json.loads(s.read_text())==spec
 else:s.write_text(json.dumps(spec,indent=2))
 failed=0
 for k in ([5] if a.smoke else [5,10,20,40]):
  cfg=C.scenario_config(dict(name=f'bj_validation_K{k}',block='core',horizons=[30],n_sim=REPS,overrides={'cohort':{'n_events':k}}));t=test_bundle(cfg,a.out/'cache')
  for rep in range(1,(1 if a.smoke else REPS)+1):
   file=a.out/'raw'/f'K{k}'/f'rep_{rep:04d}.parquet'
   if file.exists():continue
   start=time.monotonic()
   try:write_atomic(run(k,rep,cfg,t),file);print(k,rep,round(time.monotonic()-start,1),flush=True)
   except Exception:traceback.print_exc();failed+=1
 return bool(failed)
if __name__=='__main__':raise SystemExit(main())

"""Three prospective label-free-monitor pilot scores; fixed design, no outcome tuning."""
import numpy as np
from scipy.special import ndtri,stdtr
from restest import cusum as CS

def scores(c,sigma,nb=3,k=1.,lam=.2,q=.05**2/365.25):
 # All calculations use observed log creatinine, day and prior observations only.
 n=c.n; y=c.d_logcr;dp=c.d_pat;pos=c.d_pos;base=CS.baseline_mean(c,nb);R=sigma**2
 ew=np.zeros(n);ss=np.zeros(n);mean=np.zeros(n);m2=np.zeros(n);level=np.nan_to_num(base,nan=0.);P=np.full(n,R/nb);last=np.zeros(n);out={m:np.full(len(y),np.nan) for m in ['ewma','self_start','local_level']}
 for j in range(int(pos.max())+1 if len(pos) else 0):
  idx=np.flatnonzero(pos==j);p=dp[idx];x=y[idx];day=c.d_day[idx]
  if j>=nb:
   z=(x-base[p])/sigma;ew[p]=lam*z+(1-lam)*ew[p];out['ewma'][idx]=ew[p]
   s=np.sqrt(m2[p]/(j-1));s=np.where(s>1e-12,s,sigma);t=(x-mean[p])/(s*np.sqrt(1+1/j));u=ndtri(np.clip(stdtr(j-1,t),1e-12,1-1e-12));ss[p]=np.maximum(0,ss[p]+u-k);out['self_start'][idx]=ss[p]
   pred=P[p]+q*(day-last[p]);gain=pred/(pred+R);level[p]+=gain*(x-level[p]);P[p]=(1-gain)*pred;out['local_level'][idx]=(level[p]-base[p])/np.sqrt(P[p]+R/nb)
  delta=x-mean[p];mean[p]+=delta/(j+1);m2[p]+=delta*(x-mean[p]);last[p]=day
 return out

"""Exploratory exact threshold sweep for non-reset scores. No events/labels accessed."""
from bisect import bisect_left
import numpy as np

def sweep(c,score,eligible,expo,mode,target):
 score=np.asarray(score,float);eligible=np.asarray(eligible,bool)&np.isfinite(score)
 den=float(np.dot(c.weight,expo))
 if den<=0:return np.inf,np.nan,[]
 if not eligible.any():return np.inf,0.,[(np.inf,0.)]
 order=np.flatnonzero(eligible);order=order[np.argsort(-score[order],kind='stable')]
 active=[[] for _ in c.weight];count=0.;curve=[(np.inf,0.)]
 if mode not in ('each','run') and not mode.startswith('refractory'):raise ValueError(mode)
 r=int(mode[len('refractory'):]) if mode.startswith('refractory') else None
 def linked(a,b):
  if a is None or b is None or mode=='each':return False
  return b==a+1 if mode=='run' else c.d_day[b]-c.d_day[a]<=r
 start=0
 while start<len(order):
  stop=start+1;v=score[order[start]]
  while stop<len(order) and score[order[stop]]==v:stop+=1
  for i in order[start:stop]:
   p=c.d_pat[i];a=active[p];j=bisect_left(a,i);l=a[j-1] if j else None;u=a[j] if j<len(a) else None
   delta=1-int(linked(l,i))-int(linked(i,u))+int(linked(l,u))
   count+=float(c.weight[p])*delta;a.insert(j,int(i))
  curve.append((np.nextafter(v,-np.inf),count/den));start=stop
 # Rule: closest attainable rate from below, tie selects higher threshold; not original binary rule.
 feasible=[(th,rate) for th,rate in curve if rate<=target+1e-12]
 th,rate=max(feasible,key=lambda x:(x[1],x[0]))
 return th,rate,curve

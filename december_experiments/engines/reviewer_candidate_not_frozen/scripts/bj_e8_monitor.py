"""Isolated BJ E8 administrative-start diagnostics; no future data in alarm scoring."""
import numpy as np
import pandas as pd
from restest import cusum as CS,monitoring as MON
from restest.methods import get

def eligibility(c,day,nb):
 b=CS.monitoring_start(c,nb);start=np.where(b>=0,np.maximum(day,b),-1)
 eligible=(start[c.d_pat]>=0)&(c.d_day>=start[c.d_pat]);expo=np.where(start>=0,np.maximum(c.end_day-start,0)/365.25,0.)
 return start,eligible,expo

def alarms(c,score,threshold,eligible):return eligible&np.isfinite(score)&(score>threshold)

def burden(c,al,expo,mode):
 den=(c.weight*expo).sum();return float(c.weight[c.d_pat[MON.episode_starts(c,al,mode)]].sum()/den) if den>0 else np.nan

def calibrate(c,score,day,nb,mode,target):
 _,ok,expo=eligibility(c,day,nb);finite=ok&np.isfinite(score)
 if not finite.any() or (c.weight*expo).sum()<=0:return np.inf
 lo=float(score[finite].min())-1e-9;hi=float(score[finite].max())+1e-9
 if burden(c,alarms(c,score,lo,ok),expo,mode)<=target:return lo
 for _ in range(40):
  mid=(lo+hi)/2
  if burden(c,alarms(c,score,mid,ok),expo,mode)<=target:hi=mid
  else:lo=mid
 assert burden(c,alarms(c,score,hi,ok),expo,mode)<=target+1e-10
 return hi

def ceiling(c,sigma):
 e=c.event_day.astype(float);onset=e-c.prodrome_len;g=np.log1p(c.rise);a=np.full(c.n,np.nan);ok=c.event&(g>0)&(c.prodrome_len>0)
 a[ok]=np.ceil(onset[ok]+2*sigma*c.prodrome_len[ok]/g[ok]);a[(a>=e)|~ok]=np.nan
 b=np.full(c.n,np.inf);take=np.isfinite(a[c.d_pat])&(c.d_day>=a[c.d_pat])&(c.d_g>=2*sigma-1e-12);np.minimum.at(b,c.d_pat[take],c.d_day[take]);b[~np.isfinite(b)]=np.nan;return onset,a,b

def evaluate(c,al,day,nb,mode,cfg,window,oracle):
 st,ok,expo=eligibility(c,day,nb);assert not np.any(al&~ok);ws,we=MON.window_bounds(c,window,cfg);dp,dd=c.d_pat,c.d_day;inside=c.event[dp]&(dd>=ws[dp])&(dd<=we[dp]);hit=al&inside
 first=np.full(c.n,np.inf);np.minimum.at(first,dp[hit],dd[hit]);det=c.event&np.isfinite(first);w=c.weight;ev=c.event;den=w[ev].sum();wd=w[det].sum();start_flags=MON.episode_starts(c,al,mode);fa=start_flags&~inside
 overlap=np.where(ev&(st>=0),np.maximum(we-np.maximum(ws,st),0)/365.25,0.);faexpo=(w*np.maximum(expo-overlap,0)).sum();onset,a,b=oracle
 lead=c.event_day[det]-first[det];pre=det&(first<onset);after=det&~pre
 metrics={'sens':wd/den if den else np.nan,'fa_py':w[dp[fa]].sum()/faexpo if faexpo>0 else np.nan,'lead':MON._wmedian(lead,w[det]),'burden_py':burden(c,al,expo,mode),'lead0_mean':(lead*w[det]).sum()/den if den else np.nan,'pre_onset_share_caught':w[pre].sum()/wd if wd else np.nan,'post_onset_share_caught':w[after].sum()/wd if wd else np.nan,'diagnosis_before_start_share':w[ev&((st<0)|(c.event_day<=st))].sum()/den if den else np.nan,'oracle_A_missing_share':w[ev&~np.isfinite(a)].sum()/den if den else np.nan,'oracle_B_missing_share':w[ev&~np.isfinite(b)].sum()/den if den else np.nan}
 inds=np.flatnonzero(det);head=c.event_day[inds]-b[inds];frac=np.full(len(inds),np.nan);valid=np.isfinite(head)&(head>0)&(first[inds]>=onset[inds]);frac[valid]=(c.event_day[inds][valid]-first[inds][valid])/head[valid]
 events=pd.DataFrame({'synthetic_event_id':c.pid[inds],'weight':w[inds],'first_alarm':first[inds],'onset':onset[inds],'diagnosis':c.event_day[inds],'onset_to_A':a[inds]-onset[inds],'A_to_B':b[inds]-a[inds],'B_to_diagnosis':head,'alarm_minus_onset':first[inds]-onset[inds],'diagnosis_lead':c.event_day[inds]-first[inds],'headroom_fraction':frac,'alarm_before_B':np.isfinite(b[inds])&(first[inds]<b[inds])})
 return metrics,events

def run_monitor(dev,test,keep,cfg,sweep=False):
 nb=int(cfg['analysis']['baseline_draws']);target=float(cfg['analysis']['fa_target_per_year']);oracle=ceiling(test.cohort,float(cfg['measurement']['sigma_w']));rows=[];evs=[]
 for name,art in keep.items():
  if name=='_dev':continue
  m=get(name);state=art['st_all'];sdev=m.check_scores(state,dev) if name in ('cusum','rcv') else art['oof_ck'];stest=m.check_scores(state,test)
  for day in ([30,45,60,75] if sweep else [30]):
   for mode in (['run','each','refractory30'] if sweep else ['run']):
    # For native reset-CUSUM keep separate; this pilot uses non-reset score under common episode rules.
    th=calibrate(dev.cohort,sdev,day,nb,mode,target);_,ok,expo=eligibility(test.cohort,day,nb);al=alarms(test.cohort,stest,th,ok);_,dok,dexpo=eligibility(dev.cohort,day,nb);db=burden(dev.cohort,alarms(dev.cohort,sdev,th,dok),dexpo,mode)
    for window in ['study','true']:
     vals,events=evaluate(test.cohort,al,day,nb,mode,cfg,window,oracle)
     rows.append({'method':name,'start_day':day,'episode_rule':mode,'window':window,'threshold':th,'dev_burden':db,**vals})
     if sweep:evs.append(events.assign(method=name,start_day=day,episode_rule=mode,window=window))
 return pd.DataFrame(rows),pd.concat(evs,ignore_index=True) if evs else None

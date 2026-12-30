"""Supplemental draft figure: archived robustness counts, not final E2 gate."""
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'archived_robustness_cells.csv')
claims=list(dict.fromkeys(d.claim));family=list(dict.fromkeys(d.family))
labels={'oat_prodrome':'Prodrome','oat_signal':'Signal','oat_noise':'Noise','oat_missing':'Missing','oat_frequency':'Frequency','n_fixed_events':'Fixed K','n_fixed_prevalence':'Fixed prev.','realism_ipv':'IPV','realism_excursion':'Excursion','realism_retest':'Retest','realism_subclinical':'Subclinical','bracket_easy':'Easy','bracket_hard':'Hard','control_null_signal':'Null','core':'Core'}
clabel={'holds':0,'reverses':1,'within 2 MCSE':2,'not assessed':3}
cmap=ListedColormap(['#c7e5ce','#f1c6c7','#f4dfaa','#e0e0e0','#d2d8ef'])
grid=np.zeros((len(claims),len(family)));txt={}
for i,c in enumerate(claims):
 for j,f in enumerate(family):
  q=d[(d.claim==c)&(d.family==f)].status.value_counts()
  vals=[int(q.get(x,0)) for x in clabel]
  grid[i,j]=next(k for k,v in enumerate(vals) if v) if sum(v>0 for v in vals)==1 else 4
  txt[i,j]='/'.join(str(v) for v in vals)
fig,ax=plt.subplots(figsize=(17,7.5))
ax.imshow(grid,cmap=cmap,vmin=0,vmax=4,aspect='auto')
ax.set_xticks(np.arange(len(family)),[labels.get(x,x) for x in family],rotation=45,ha='right',fontsize=9)
ax.set_yticks(np.arange(len(claims)),[x.replace('reference','ref.').replace('absolute','abs.').replace(' (native)','') for x in claims],fontsize=9)
for (i,j),s in txt.items():ax.text(j,i,s,ha='center',va='center',fontsize=8)
ax.set_xticks(np.arange(-.5,len(family),1),minor=True);ax.set_yticks(np.arange(-.5,len(claims),1),minor=True);ax.grid(which='minor',color='white',linewidth=1);ax.tick_params(which='minor',bottom=False,left=False)
for sp in ax.spines.values():sp.set_visible(False)
ax.set_title('Archived scenario robustness at H = 30 days',loc='left',fontsize=14,pad=16)
fig.text(.03,.045,'Cell counts: holds / reverses / within 2 MCSE / not assessed. Monitoring cells screened on mean false-alarm rate; native rules differ.',fontsize=10)
fig.text(.03,.020,'Original 50 scenarios only; descriptive simulation precision, not formal tests or the final five-variant holdout gate.',fontsize=10)
fig.legend(handles=[Patch(color=cmap(i),label=l) for i,l in enumerate(['All hold','All reverse','All within 2 MCSE','All not assessed','Mixed'])],loc='lower center',bbox_to_anchor=(.64,.105),ncol=5,frameon=False,fontsize=9)
fig.subplots_adjust(left=.30,bottom=.26,right=.985,top=.91)
fig.savefig(p/'archived_robustness_draft.pdf',bbox_inches='tight');fig.savefig(p/'archived_robustness_draft.png',dpi=120,bbox_inches='tight')

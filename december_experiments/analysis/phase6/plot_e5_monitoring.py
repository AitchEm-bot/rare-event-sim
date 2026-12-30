"""Draft E5 paired monitoring figure; descriptive MCSE, not clinical evidence."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
p=Path(__file__).resolve().parent
d=pd.read_csv(p/'draft_monitoring_panel_B.csv')
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42})
fig,ax=plt.subplots(1,2,figsize=(7.0,3.3),layout='constrained',gridspec_kw={'width_ratios':[1.05,1]})
colors={'fitted':'#2B6E9C','oof':'#C45C37'}
for prot,g in d.groupby('protocol'):
 g=g.sort_values('K');k=g.K
 ax[0].errorbar(k,g.difference_detector_minus_cusum,yerr=2*g.difference_mcse,marker='o',mfc=colors[prot],color=colors[prot],lw=1.5,capsize=3,label={'fitted':'Fitted score','oof':'Out-of-fold score'}[prot])
 ax[1].errorbar(k,g.detector,yerr=2*g.detector_mcse,marker='o',color=colors[prot],lw=1.5,capsize=3,label={'fitted':'Detector: fitted','oof':'Detector: OOF'}[prot])
g=d[d.protocol=='fitted'].sort_values('K')
ax[1].errorbar(g.K,g.cusum,yerr=2*g.cusum_mcse,color='#383838',marker='s',lw=1.4,capsize=3,label='CUSUM')
ax[0].axhline(0,color='0.5',lw=.7)
ax[1].axhspan(.45,.58,color='#2B6E9C',alpha=.07,label='Detector mean gate')
ax[1].axhspan(.49,.51,color='gray',alpha=.17,label='CUSUM mean gate')
ax[1].axhline(.5,color='0.4',ls='--',lw=.9)
ax[0].set(title='A  Sensitivity contrast',ylabel='Detector – CUSUM sensitivity',xlabel='Development event count')
ax[1].set(title='B  Realised alarm burden',ylabel='Total episodes per patient-year',xlabel='Development event count')
for x in ax:
 x.set_xticks([5,10,20,40]);x.spines[['top','right']].set_visible(False);x.grid(axis='y',color='0.9',lw=.6);x.set_axisbelow(True)
ax[0].legend(loc='lower right',frameon=False)
ax[1].legend(loc='upper right',frameon=False,ncol=1)
ax[1].set_ylim(.415,.62)
fig.savefig(p/'draft_e5_monitoring.pdf',bbox_inches='tight',pad_inches=.06)
fig.savefig(p/'draft_e5_monitoring.png',dpi=180,bbox_inches='tight',pad_inches=.06)

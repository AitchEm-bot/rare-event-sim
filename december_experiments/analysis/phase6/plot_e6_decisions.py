"""E6 fixed-prevalence decision, coverage and alarm-burden plots.

Full mode refuses incomplete E6 data. Pilot mode is an explicitly labelled
layout check, not submission evidence. No fitting or threshold changes.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p=argparse.ArgumentParser()
p.add_argument('--pilot',action='store_true',help='Use pilot only for labelled preview')
p.add_argument('--out',type=Path,default=None)
args=p.parse_args()
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'phase2'
out=args.out or ROOT/'phase6'
if args.pilot:
    source=BASE/'e6_pilot/tables/fixed_prevalence_curve.csv'
    stage='E6_pilot'; reps=50; prefix='PREVIEW_E6_pilot'
else:
    source=BASE/'e6_full/tables/fixed_prevalence_full.csv'
    stage='E6_all250'; reps=250; prefix='draft_E6_full'
    assert (BASE/'e6_full.exit').read_text().strip()=='0','E6 runner not verified'
    assert len(list((BASE/'e6_full/raw').glob('*/rep_*.parquet')))==1500
d=pd.read_csv(source)
d=d[d.stage.isin(['E5_full',stage]) & (d.strategy=='cv') &
    (d.reference_target=='reference') & np.isclose(d.event_proportion,.10)].copy()
d=d[(d.metric=='auroc') | ((d.metric=='sensitivity') & (d.rule=='run') & (d.window=='study'))]
assert set(d.K)=={20,40,80,160}
assert d.loc[d.stage=='E5_full','n_replicates'].eq(500).all()
assert d.loc[d.stage==stage,'n_replicates'].eq(reps).all()
assert not d.duplicated(['negative_control','K','pair','protocol']).any()
out.mkdir(parents=True,exist_ok=True)
for nc in (False, True):
    a=d[d.negative_control==nc].copy()
    assert len(a)==16, (nc,len(a))
    fitted=a[(a.pair=='lr_d14-cusum')&(a.protocol=='fitted')].sort_values('K')
    oof=a[(a.pair=='lr_d14-cusum')&(a.protocol=='oof')].sort_values('K')
    assert np.allclose(fitted.cusum_test_burden,oof.cusum_test_burden,rtol=0,atol=1e-12), 'CUSUM burden differs across detector calibration protocols: plot separately'
    label='no creatinine signal' if nc else 'core signal'
    a.to_csv(out/f'{prefix}_{"null" if nc else "core"}_source.csv',index=False)
    plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42})
    fig,ax=plt.subplots(2,2,figsize=(7.5,6.1),layout='constrained')
    colors=['#276388','#A85727','#2C7762','#865099']
    styles=['o','s','D','^']
    series=[
        ('hybrid-lr','landmark','Hybrid − LR'),
        ('lr-calendar','landmark','LR − calendar'),
        ('lr_d14-cusum','fitted','Detector − CUSUM: fitted'),
        ('lr_d14-cusum','oof','Detector − CUSUM: OOF'),
    ]
    for i,(pair,prot,name) in enumerate(series):
        g=a[(a.pair==pair)&(a.protocol==prot)].sort_values('K')
        assert g.K.tolist()==[20,40,80,160],(pair,prot,g.K.tolist())
        c=colors[i];m=styles[i]
        target=ax[0,0] if i<2 else ax[0,1]
        def plot_ci(axis,metric,label=name):
            y=g[f'{metric}_rate'].to_numpy()
            lo=g[f'{metric}_ci_lo'].to_numpy();hi=g[f'{metric}_ci_hi'].to_numpy()
            finite=np.isfinite(y)&np.isfinite(lo)&np.isfinite(hi)
            if finite.any():
                axis.errorbar(g.K.to_numpy()[finite],y[finite],
                    yerr=np.vstack([np.maximum(0,y[finite]-lo[finite]),np.maximum(0,hi[finite]-y[finite])]),
                    marker=m,color=c,capsize=2.5,lw=1.2,label=label)
        plot_ci(target,'correct_decisive')
        plot_ci(ax[1,0],'coverage_conditional')
        if i>=2:
            ax[1,1].plot(g.K,g.detector_test_burden,marker=m,color=c,lw=1.2,
                label='Detector: '+prot.upper())
            if i==2:
                ax[1,1].plot(g.K,g.cusum_test_burden,marker='s',color='#343434',
                    lw=1.2,label='CUSUM')
    for x in ax[0,:]:
        x.axhline(.80,color='.4',ls='--',lw=.8,label='80% benchmark')
        x.set_ylim(-.02,1.02)
        x.set_ylabel('Correct decisive proportion')
    ax[1,0].axhline(.95,color='.4',ls='--',lw=.8,label='Nominal 95%')
    ax[1,0].set_ylim(-.02,1.02)
    ax[1,0].set_ylabel('Conditional interval coverage')
    ax[1,1].axhspan(.45,.58,color='#2C7762',alpha=.06,label='Detector mean band')
    ax[1,1].axhspan(.49,.51,color='gray',alpha=.15,label='CUSUM mean band')
    ax[1,1].axhline(.5,color='.4',ls='--',lw=.8)
    ax[1,1].set_ylabel('Episodes per patient-year')
    for x,title in zip(ax.flat,['A  Landmark AUROC decisions','B  Monitoring sensitivity decisions','C  Reference coverage','D  Realised mean alarm burden']):
        x.set_title(title,loc='left');x.set_xscale('log',base=2)
        x.set_xticks([20,40,80,160],labels=[20,40,80,160])
        x.set_xlim(17,190);x.set_xlabel('Development event count')
        x.grid(axis='y',color='.91',lw=.6);x.set_axisbelow(True)
        x.spines[['top','right']].set_visible(False)
        x.legend(frameon=True,facecolor='white',framealpha=0.95,edgecolor='none',fontsize=7,loc='best')
    title=('PILOT PREVIEW — NOT FINAL RESULTS' if args.pilot else 'DRAFT — FULL RUN, AUTHOR REVIEW PENDING')
    fig.suptitle(f'{title}\nFixed 10% event proportion: {label}\nK20: E5 (500 replicates); K40–160: E6 ({reps} per scenario)',fontsize=10)
    suffix='null' if nc else 'core'
    fig.savefig(out/f'{prefix}_{suffix}.pdf',bbox_inches='tight',pad_inches=.1)
    fig.savefig(out/f'{prefix}_{suffix}.png',dpi=180,bbox_inches='tight',pad_inches=.1)
    plt.close(fig)
print(f'{prefix}: {len(d)} verified source rows; separate core and no-signal figures. No clinical or sample-size claim.')

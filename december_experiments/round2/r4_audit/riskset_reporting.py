from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse
def run(inp,out):
    d=pd.read_csv(inp); selected=d[(d.K==20)&d.scenario.isin(['core_K20','timing50_K20','timingflat_K20'])].copy()
    assert set(selected.scenario)=={'core_K20','timing50_K20','timingflat_K20'}
    t=selected[selected.day.isin([63,301])].sort_values(['scenario','day'])
    assert len(t)==6
    out.mkdir(parents=True,exist_ok=True)
    t.to_csv(out/'riskset_K20_early_late.csv',index=False)
    fig,ax=plt.subplots(figsize=(6.4,3.6),constrained_layout=True)
    labs={'core_K20':'Primary timing','timing50_K20':'Concentrated timing','timingflat_K20':'Near-uniform timing'}
    colors={'core_K20':'#15607a','timing50_K20':'#a34022','timingflat_K20':'#595c9e'}
    lstyles={'core_K20':'-','timing50_K20':'--','timingflat_K20':':'}
    for key,g in selected.groupby('scenario'):
        ax.plot(g.day,100*g.eligible_prevalence_sim,label=labs[key],color=colors[key],ls=lstyles[key],lw=2)
    ax.set_xlabel('Landmark day since transplantation')
    ax.set_ylabel('Weighted eligible 30-day prevalence (%)')
    ax.set_ylim(bottom=0)
    ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False)
    fig.savefig(out/'riskset_prevalence_K20.pdf')
    print(t[['scenario','day','event_mass_unconditional','conditional_risk_theory','eligible_prevalence_sim']].to_string(index=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('output',type=Path)
    a=ap.parse_args();run(a.input,a.output)

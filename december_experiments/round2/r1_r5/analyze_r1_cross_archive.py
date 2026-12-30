"""Post-hoc paired join of archived E5 detector and native/nonreset CUSUM.
No fitting or test-bundle generation. Abort unless source/config/native-output identity checks hold for all four core strata and both windows.
"""
import argparse, hashlib, json, copy
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import pyarrow.dataset as ds
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--overlay',required=True,type=Path);p.add_argument('--original',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
a=p.parse_args(); O=a.original.resolve(); R=a.overlay.resolve(); OUT=a.out.resolve(); OUT.mkdir(exist_ok=True,parents=True)
assert O not in OUT.parents and R not in OUT.parents and OUT not in [O,R]
D=R/'december_experiments'
P=D/'engines/paired'
# Match relevant frozen source and configuration files exactly; no source rewriting.
checks=[]
for path in ['configs/base.yaml','configs/grid.yaml','src/restest/data.py','src/restest/generator.py','src/restest/cusum.py','src/restest/monitoring.py','src/restest/features.py','src/restest/config.py','src/restest/methods.py','scripts/harmonised_monitoring.py']:
    oh=hashlib.sha256((O/path).read_bytes()).hexdigest(); ph=hashlib.sha256((P/path).read_bytes()).hexdigest()
    assert oh==ph, path
    checks.append(dict(path=path,original_sha256=oh,paired_sha256=ph,match=True))
pd.DataFrame(checks).to_csv(OUT/'r1_cross_archive_hash_identity.csv',index=False)
sys.path.insert(0,str(O/'src'))
from restest import config as C
spec=json.loads((D/'results/e5_full/run_spec.json').read_text())
e5cfg={x['scenario']['name']:x for x in spec['configs']}
grid={s['name']:s for s in C.load_grid()}
cores=[f'core_K{k}' for k in [5,10,20,40]]
for n in cores:
    orig=C.scenario_config(grid[n])
    # E5 requested only the primary landmark horizon. Data-generation settings otherwise identical.
    orig['analysis']['horizons']=[30];orig['scenario']['horizons']=[30]
    assert orig==e5cfg[n], (n,[k for k in orig if orig[k]!=e5cfg[n][k]])
rows=[]; ident=[]
for scen in cores:
    e5=ds.dataset([str(x) for x in sorted((D/'results/e5_full/raw'/scen).glob('rep_*.parquet'))],format='parquet').to_table().to_pandas()
    h=ds.dataset([str(x) for x in sorted((O/'results/harmonised/raw'/scen).glob('rep_*.parquet'))],format='parquet').to_table().to_pandas()
    h=h[(h.method=='cusum')&(h.horizon==30)&(h.strategy.isin(['native@0.5','run@0.5']))&(h.metric.isin(['sens','burden_py']))&(h.rep<=500)]
    assert len(h)==500*2*2 and e5.rep.nunique()==500
    for win,src in [('study','true_alt'),('true','value')]:
        wide=h.pivot(index='rep',columns=['strategy','metric'],values=src)
        wide.columns=['_'.join(x) for x in wide.columns]
        wide=wide.rename(columns={'native@0.5_sens':'reset_sens','native@0.5_burden_py':'reset_burden','run@0.5_sens':'nonreset_sens','run@0.5_burden_py':'nonreset_burden'})
        assert list(wide.index)==list(range(1,501))
        for proto in ['oof','fitted']:
            base=e5[(e5.metric=='sensitivity')&(e5.strategy=='cv')&(e5.rule=='native')&(e5.window==win)&(e5.protocol==proto)].set_index('rep').sort_index()
            assert list(base.index)==list(wide.index)
            # Exact shared native reference anchor alignment, not merely means.
            diffs={}
            for old,new in [('independent_cusum_sensitivity','reset_sens'),('test_burden_b','reset_burden')]:
                dnp=(base[old]-wide[new]).abs()
                diffs[old]=dnp.max()
                assert np.allclose(base[old],wide[new],rtol=0,atol=1e-12), (scen,win,proto,old,dnp.max())
            ident.append(dict(scenario=scen,window=win,protocol=proto,n=500,configs_equal_except_horizons=True,
                              native_sensitivity_max_abs_difference=diffs['independent_cusum_sensitivity'],
                              native_burden_max_abs_difference=diffs['test_burden_b']))
            # Detector thresholds are unchanged by CUSUM rule (native and run both group consecutive detector alarms).
            grp=e5[(e5.metric=='sensitivity')&(e5.strategy=='cv')&(e5.rule=='run')&(e5.window==win)&(e5.protocol==proto)].set_index('rep').sort_index()
            for col in ['independent_detector_sensitivity','test_burden_a','threshold']:
                assert np.array_equal(base[col],grp[col]),(scen,win,proto,col)
            z=base[['independent_detector_sensitivity','test_burden_a','reference']].join(wide,how='inner',validate='one_to_one')
            assert len(z)==500
            assert np.allclose(z.independent_detector_sensitivity-z.reset_sens,z.reference,rtol=0,atol=1e-12)
            for alg,s,b in [('reset_each','reset_sens','reset_burden'),('nonreset_consecutive','nonreset_sens','nonreset_burden')]:
                gap=z.independent_detector_sensitivity-z[s]; bgap=z.test_burden_a-z[b]
                rows.append(dict(scenario=scen,K=int(scen[6:]),window=win,protocol=proto,algorithm=alg,n=len(z),
                                 detector_sens=z.independent_detector_sensitivity.mean(),cusum_sens=z[s].mean(),
                                 sensitivity_gap=gap.mean(),sensitivity_gap_mcse=gap.sem(),
                                 detector_burden=z.test_burden_a.mean(),cusum_burden=z[b].mean(),
                                 burden_gap=bgap.mean(),burden_gap_mcse=bgap.sem()))
pd.DataFrame(ident).to_csv(OUT/'r1_cross_archive_native_identity.csv',index=False)
d=pd.DataFrame(rows).sort_values(['K','window','protocol','algorithm'])
d.to_csv(OUT/'r1_cross_archive_direct_detector_comparison.csv',index=False)
print(f'Cross-archive native anchor checked {len(ident)*500:,} scenario/rep/window/protocol records; max native sensitivity/burden discrepancy {max(max(i["native_sensitivity_max_abs_difference"],i["native_burden_max_abs_difference"]) for i in ident):g}')
print(d.query("window=='study'").round(4).to_string(index=False))

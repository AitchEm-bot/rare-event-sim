from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent/'new_monitor_pilot'
files=sorted(p.glob('raw/*/*.parquet'))
assert len(files)==130, len(files)
d=pd.concat(map(pd.read_parquet,files),ignore_index=True)
g=['scenario','family','K','method','episode_rule','window']
metrics=['sens','fa_py','lead','burden_py','lead0_mean','pre_onset_share_caught']
x=d.groupby(g)[metrics].agg(['mean','std','count'])
x.columns=['_'.join(i) for i in x.columns]
x=x.reset_index()
assert x['sens_count'].eq(10).all()
for m in metrics:x[m+'_mcse']=x[m+'_std']/x[m+'_count']**.5
x.to_csv(p/'cell_summary.csv',index=False)
core=x[(x.family=='core')&(x.episode_rule=='run')&(x.window=='true')]
print('families', d.family.unique())
print(core[['K','method','sens_mean','fa_py_mean','sens_mcse']].to_string(index=False))

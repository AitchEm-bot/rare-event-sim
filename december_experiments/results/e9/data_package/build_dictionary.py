"""Inventory column types from actual Parquet representative files.
Snapshot listing excludes unfinished outputs. All individually committed
E5/E6 files are additionally checked for 28 unique estimand rows.
"""
from pathlib import Path
import pandas as pd
import pyarrow.parquet as pq
p=Path(__file__).resolve().parent;root=p.parents[2]
targets=['digital_twin_kidney-main/results/full/raw','phase2/e5_full/raw','phase2/e6_full/raw','phase2/e1_e2_e8_pilot/raw','phase2/e1_e2_e8_pilot/diagnostics','phase2/e1_e2_e8_pilot/events','phase2/e1_e2_e8_pilot/monitor','phase2/e4/pilot/raw','phase2/new_monitor_pilot/raw','phase2/validation_pilot/raw','phase2/calendar_ncv_pilot/raw']
cols=[];inv=[]
for t in targets:
 fs=sorted((root/t).glob('*/*.parquet'))
 if not fs:continue
 f=fs[0];a=pq.ParquetFile(f)
 for x in a.schema_arrow:cols.append(dict(dataset=t,field=x.name,storage_type=str(x.type),representative_file=str(f.relative_to(root))))
 inv.append(dict(dataset=t,files_at_scan=len(fs),example_rows=a.metadata.num_rows,verification_scope='representative schema'))
pd.DataFrame(cols).to_csv(p/'parquet_schema.csv',index=False)
pd.DataFrame(inv).to_csv(p/'dataset_inventory.csv',index=False)
key=['scenario','rep','pair','strategy','rule','window','metric','protocol']
for t in targets[1:3]:
 fs=sorted((root/t).glob('*/*.parquet'))
 failures=[];rows=0
 for i,f in enumerate(fs):
  try:
   d=pq.read_table(f,columns=key+['interval_defined','n_defined']).to_pandas()
   rows+=len(d)
   if len(d)!=28 or d.duplicated(key).any() or set(d.scenario)!={f.parent.name} or set(d.rep)!={int(f.stem.split('_')[1])}:failures.append(str(f.relative_to(root)))
  except Exception as e:failures.append(f'{f.relative_to(root)}: {e!r}')
 print(t,'files',len(fs),'rows',rows,'failed files',len(failures),flush=True)
 inv.append(dict(dataset=t,files_at_scan=len(fs),example_rows=28,verification_scope='ALL listed files: key uniqueness, count, identity; failed='+str(len(failures))))
 if failures:(p/(t.split('/')[1]+'_failures.txt')).write_text('\n'.join(failures))
pd.DataFrame(inv).to_csv(p/'dataset_inventory.csv',index=False)

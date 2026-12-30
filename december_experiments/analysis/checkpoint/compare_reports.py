"""Compare generated outputs, archive snapshots and the existing manuscript."""
import sys, re
from pathlib import Path
import pandas as pd
R=Path(sys.argv[1]); A=Path(sys.argv[2]); M=Path(sys.argv[3])
rows=[]
for g in ['full','review','harmonised','revision2']:
 old=A/'original_tables'/g; new=R/'results'/g/('tables' if g!='revision2' else '')
 for f in sorted(old.glob('*.csv')):
    if not (new/f.name).exists(): continue
    x=pd.read_csv(f); y=pd.read_csv(new/f.name)
    if f.name=='table1_scenarios.csv':
        x=x.sort_values('scenario').reset_index(drop=True);y=y.sort_values('scenario').reset_index(drop=True)[x.columns]
    try:
        pd.testing.assert_frame_equal(x,y,check_exact=False,rtol=1e-10,atol=1e-12)
        status='MATCH'
    except AssertionError:status='DIFF'
    rows.append(dict(group=g,name=f.name,status=status,comparison='CSV numerical tolerance (rtol 1e-10, atol 1e-12)'))
 for f in sorted(old.glob('*.tex')):
    if (new/f.name).exists():
        rows.append(dict(group=g,name=f.name,status='MATCH' if f.read_bytes()==(new/f.name).read_bytes() else 'DIFF',comparison='byte exact'))
pd.DataFrame(rows).to_csv(A/'report_comparison.csv',index=False)
p=re.compile(r'%<<([^/][^>]+)>>\s*(.*?)%<</\1>>',re.S)
a=dict(p.findall((R/'paper/main.tex').read_text()));b=dict(p.findall('\n'.join((M/x).read_text() for x in ['main.tex','appendices.tex'])))
def datarows(s):
 s=re.sub(r'\\cite\{[^}]+\}','',s)
 return [re.findall(r'(?<![a-zA-Z])[-+]?\d+(?:[.,]\d+)*(?:%|\\%)?', x) for x in s.splitlines() if '&' in x and '\\\\' in x and not x.lstrip().startswith(('%','\\multicolumn')) and r'\multicolumn' not in x and re.search(r'\d',x)]
out=[]
for k,x in b.items():
 if k not in a:out.append({'block':k,'status':'MISSING'});continue
 o,n=datarows(a[k]),datarows(x)
 out.append({'block':k,'original_numeric_rows':len(o),'current_numeric_rows':len(n),'status':'MATCH' if o==n else 'DIFF'})
pd.DataFrame(out).to_csv(A/'manuscript_table_comparison.csv',index=False)
print(pd.DataFrame(rows).groupby(['group','status']).size(),pd.DataFrame(out).status.value_counts())

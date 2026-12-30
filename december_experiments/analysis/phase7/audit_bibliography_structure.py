"""Structural citation coverage, not source-level verification."""
from pathlib import Path
import re,csv
p=Path(__file__).resolve().parent;repo=p.parent/'digital_twin_kidney-main/paper'
bib=(repo/'references.bib').read_text()
main=(repo/'main.tex').read_text()
main='\n'.join(line.split('%',1)[0] if '%' in line and r'\%' not in line else line for line in main.splitlines())
parts=re.split(r'(?=^@)',bib,flags=re.M);rows=[]
for b in parts:
 m=re.match(r'@(\w+)\{([^,]+),',b)
 if not m:continue
 typ,key=m.groups()
 def field(name):
  q=re.search(r'(?im)^\s*'+name+r'\s*=\s*(.+)',b)
  return q.group(1).strip().rstrip(',') if q else ''
 rows.append({'key':key,'type':typ,'title':field('title'),'year':field('year'),'author':field('author'),'doi':field('doi'),'url':field('url')})
keys=[r['key'] for r in rows]
citations=[]
for m in re.finditer(r'\\cite[a-zA-Z]*\s*(?:\[[^\]]*\]\s*){0,2}\{([^}]+)\}',main):
 citations.extend(x.strip() for x in m.group(1).split(','))
for r in rows:r['cite_count']=citations.count(r['key']);r['source_status']='Not inferred from structural audit'
with (p/'bib_structure.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('entries',len(rows),'unique keys',len(set(keys)),'citation occurrences',len(citations),'distinct cited keys',len(set(citations)))
print('uncited',sorted(set(keys)-set(citations)))
print('missing bib keys',sorted(set(citations)-set(keys)))
print('no DOI field',sum(not r['doi'] for r in rows))
assert len(keys)==len(set(keys)) and not (set(citations)-set(keys))

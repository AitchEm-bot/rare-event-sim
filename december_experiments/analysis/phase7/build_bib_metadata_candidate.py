"""Add only missing verified metadata to an independent candidate."""
from pathlib import Path
import csv, re, hashlib

root = Path(__file__).resolve().parent
src = root.parent / 'digital_twin_kidney-main/paper/references.bib'
out = root / 'references_metadata_candidate.bib'
data = list(csv.DictReader((root/'verified_bib_additions.csv').open()))
original = src.read_text()
assert len({r['key'] for r in data}) == len(data)
entries = re.findall(r'(?ms)^@\w+\{([^,]+),.*?^\}', original)
assert len(entries) == len(set(entries)) == 70
result = original
additions = []
for row in data:
    key, field, value = (row[k] for k in ('key','field','value'))
    pattern = re.compile(r'(?ms)(^@\w+\{' + re.escape(key) + r',.*?)(\n\})')
    matches = list(pattern.finditer(result))
    assert len(matches) == 1, key
    entry = matches[0][1]
    old = re.search(r'(?m)^\s*'+field+r'\s*=\s*\{([^}]+)\}', entry)
    if old:
        assert old.group(1) == value, (key, old.group(1), value)
        continue
    extension = ('' if entry.rstrip().endswith(',') else ',')+f'\n  {field:<7} = {{{value}}}'
    result = result[:matches[0].start()] + entry + extension + matches[0][2] + result[matches[0].end():]
    additions.append(key)
assert re.findall(r'(?ms)^@\w+\{([^,]+),.*?^\}', result) == entries
assert result.count('{') == result.count('}')
out.write_text(result)
print('Original sha256:', hashlib.sha256(src.read_bytes()).hexdigest())
print('Candidate sha256:', hashlib.sha256(out.read_bytes()).hexdigest())
print('Original and candidate entries:',len(entries))
print('Metadata additions:',len(additions),', '.join(additions))
print('Still missing both DOI and URL:',[k for k,b in re.findall(r'(?ms)^@\w+\{([^,]+),(.*?)^\}',result) if not re.search(r'(?mi)^\s*(doi|url)\s*=',b)])

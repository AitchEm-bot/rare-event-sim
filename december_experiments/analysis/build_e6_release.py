"""Build a self-contained full E6 evidence archive once final review exists.
The archive supplements previously saved E5 and original-study records.
"""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from datetime import datetime
from zoneinfo import ZoneInfo
import hashlib,json
R=Path(__file__).resolve().parent
W=R.parent; ROOT=W.parent; OUT=ROOT/'deliverables'/'BJ_Dec23_E6_Full_Evidence.zip'
assert (R/'e6_full.exit').read_text().strip()=='0'
assert (R/'active_e6_20261223_225839.exit').read_text().strip()=='0'
assert (R/'closeout_review/integrity_final.log').read_text().strip().endswith('Integrity errors: 0')
assert (R/'closeout_review/BJ_E6_Closeout_Review.md').is_file()
raw=list((R/'e6_full/raw').glob('*/rep_*.parquet'));assert len(raw)==1500
assert (R/'e9/closeout_registry.log').read_text().splitlines()[-1].startswith('20/20')
files=raw+list((R/'e6_full/tables').glob('*'))+[R/'e6_full/run_spec.json',R/'e6_full.exit',R/'active_e6_20261223_225839.log',R/'active_e6_20261223_225839.exit',R/'BJ_E5_Full_Report.md',R/'BJ_E6_Pilot_Report.md',R/'BJ_E7_Reference_Lift_Report.md',R/'BJ_E3_E4_Audit.md',R/'BJ_E1_Generator_Audit_Report.md',R/'BJ_E8_Ceiling_Report.md',R/'BJ_Calendar_NCV_Report.md',R/'closeout_pilots.py',R/'closeout_e6.py',R/'build_e6_release.py',R/'e9/build_closeout_registry.py',R/'e9/check_closeout_registry.py',R/'e9/closeout_registry.json',R/'e9/closeout_registry.log',R/'e9/verify_checkpoint.py']
files += [R/'e9/data_package/DATA_DICTIONARY.md',R/'e9/data_package/README_DRAFT.txt',W/'checkpoint/requirements-linux-py311.lock.txt']
files+=list((R/'closeout_review').glob('*'))+list((W/'phase6').glob('draft_E6_full_*'))+[W/'phase6/plot_e6_decisions.py']
for f in ['e1_e2_e8_pilot/completion.csv','e1_e2_e8_pilot/reactivity_summary.csv','e1_e2_e8_pilot/landmark_summary.csv','e1_e2_e8_pilot/monitor_summary.csv','e4/pilot/tables/summary_estimates.csv','validation_combined/pilot_summary.csv','validation_combined/replicate_records.csv']:
    files.append(R/f)
# Config and code needed to recreate report; preserve source paths.
for rel in ['scripts/run_e6.py','scripts/run_e6_full.py','scripts/report_e6.py','scripts/report_e6_full.py','scripts/run_e5.py']:
    files.append(W/'digital_twin_kidney-main'/rel)
files=sorted(set(files));assert all(p.is_file() for p in files)
index=[]
for p in files:
    index.append({'path':str(p.relative_to(W)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
meta={'created_dubai':datetime.now(ZoneInfo('Asia/Dubai')).isoformat(),'scope':'Full E6 computational evidence plus descriptive pilot and E6 author-review summaries; not a submission-ready or independent reviewer-reproduction package. Reuse existing E5 full raw archive and frozen source checkpoints; synthetic caches omitted. All 300 E6 pilot replicates are included in 1500. No manuscript or clinical claims approved.','files':index}
tmp=OUT.with_suffix('.tmp')
assert not OUT.exists(), 'Do not replace a saved evidence archive silently'
with ZipFile(tmp,'w',compression=ZIP_DEFLATED,compresslevel=3) as z:
    for p in files:z.write(p,p.relative_to(W))
    z.writestr('E6_EVIDENCE_INDEX.json',json.dumps(meta,indent=2)+'\n')
with ZipFile(tmp) as z:
    assert z.testzip() is None
    assert len([n for n in z.namelist() if '/e6_full/raw/' in n])==1500
tmp.rename(OUT)
print(OUT,OUT.stat().st_size,len(index),'indexed files')

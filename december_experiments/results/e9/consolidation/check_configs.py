from pathlib import Path
import subprocess,json,sys
r=Path(__file__).resolve().parents[3];py=r/'.venv311/bin/python'
cmd='''import json,sys;sys.path.insert(0,"src");from restest import config as C
for g in ["configs/grid.yaml","configs/grid_review.yaml"]:
 print(json.dumps([C.scenario_config(c) for c in C.load_grid(g)],sort_keys=True))
'''
def get(repo,code):return subprocess.check_output([str(py),'-c',code],cwd=r/repo,text=True)
assert get('digital_twin_kidney-main',cmd)==get('bj_reviewer_candidate',cmd)
print('all original main and review merged configurations identical')
e4='import json,sys;sys.path.insert(0,"src");from restest import config as C;print(json.dumps([C.scenario_config(c) for c in C.load_grid("configs/bj_e4.yaml")],sort_keys=True))'
assert get('bj_fixed_grid',e4)==get('bj_reviewer_candidate',e4)
print('all 4 E4 merged configurations identical')
variants='import json,sys;sys.path.insert(0,"scripts");from run_bj_variant_pilot import configs;print(json.dumps(configs(),sort_keys=True))'
assert get('bj_extensions',variants)==get('bj_reviewer_candidate',variants)
print('all 24 variant merged configurations identical')

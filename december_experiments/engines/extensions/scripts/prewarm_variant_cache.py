"""Race-free cache prewarming, without altering any frozen pilot source."""
from pathlib import Path
import tempfile,os
from run_bj_variant_pilot import configs
from restest.data import test_bundle
target=Path('../phase2/e1_e2_e8_pilot/cache').resolve();target.mkdir(parents=True,exist_ok=True)
with tempfile.TemporaryDirectory(dir=target.parent) as td:
 for cfg in configs():
  name=cfg['scenario']['name']+'_test.joblib';dest=target/name
  if dest.exists():continue
  test_bundle(cfg,Path(td))
  try:os.link(Path(td)/name,dest);print('prewarmed',name,flush=True)
  except FileExistsError:print('already available',name,flush=True)

# Can you trust a monitoring model built on five rejections?

Simulation code and results for **"Reliability of longitudinal monitoring under rare-event conditions: a simulation study in kidney transplantation"** by Alghala Alameri and Hani Moustafa, University of Wollongong in Dubai. A paper on this work is in preparation.

Most kidney-transplant cohorts contain only a handful of rejections. We simulated cohorts of 200 patients with 5 to 40 rejections, built six monitoring methods on each one, and compared the performance a study would report with the performance the same model has on 50,000 new simulated patients.

**All data are synthetic.** There are no patient records here, and nothing in this repository says how well any method works in a clinic.

![Three simulated patients. Creatinine rises before a rejection, but also in a patient with a temporary bump and no rejection. The CUSUM chart below each patient raises an alarm in both.](docs/images/examples.png)

*Three simulated patients. Top: creatinine readings. Bottom: the CUSUM statistic, which raises an alarm when it crosses the dashed line. The middle patient is a false alarm.*

## What came out

- **Scores measured on the training patients were badly inflated.** With five rejections, AUROC was too high by 0.21 for logistic regression and 0.39 for LightGBM.
- **Cross-validation removed most of that bias but stayed noisy.** With five rejections, the cross-validated AUROC of logistic regression ran from 0.24 to 0.88 across the central 95% of repeats.
- **The best method depended on the measure.** A model that knows only the time since transplant had the highest mean AUROC in 41 of 50 scenarios, but the highest average precision in only 17.
- **CUSUM caught more rejections than the prediction models at the same alarm target:** 30 to 32% against 15 to 25%, at 0.5 alarms per patient-year. That lead shrank or reversed with correlated measurement errors, a drifting baseline, or models trained to detect rejection directly.
- **Some "detections" were luck.** With no creatinine signal at all, the prediction models still raised an alarm in the detection window for 9 to 13% of rejections, and CUSUM for 3 to 4%.

![Error in the estimated AUROC against the number of rejections, for four methods and six ways of estimating it. Training-set estimates are far too high for logistic regression, LightGBM and the hybrid.](docs/images/optimism.png)

*Estimated AUROC minus true AUROC. "Apparent" means measured on the training patients. The scales differ between panels. Bars are 95% Monte Carlo intervals.*

![Table of thirteen findings across fifteen groups of scenarios, showing where each one holds, reverses or is mixed.](docs/images/robustness.png)

*Which findings hold across the 50 main scenarios, by scenario family.*

## Read this before using the numbers

- Every scenario comes from one family of simulated data. The shape and size of the creatinine rise before rejection are assumptions. [`notes/PARAMETERS.md`](notes/PARAMETERS.md) says which values have a source and which are ours.
- The plan was written before the main run, but only its file date shows that, because the project was not under version control yet. The review run, the common alarm rules and all the December experiments were added after earlier results were known. [`notes/DECISIONS.md`](notes/DECISIONS.md) records when and why.
- [`RESULTS.md`](RESULTS.md) is the record of the October runs. Where it differs from the later re-analysis, use [`december_experiments/round2/`](december_experiments/round2/README.md).
- Nobody outside the project has repeated the full simulations yet.
- The dated notes mention AI assistants (Claude and ChatGPT) that helped with the design, code and analysis. They also mention some internal drafts and logs that are not included here.

## Reproduce it

You need Python 3.11. The repository is about 750 MB in 38,000 files, so cloning takes a while. On Windows, run `git config --global core.longpaths true` first.

```bash
git clone https://github.com/AitchEm-bot/rare-event-sim.git
cd rare-event-sim
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

**1. Check the headline numbers and redraw figures (seconds).**

```bash
python paper/biometrical_journal/evidence/verify_headlines.py     # 57 checks
python paper/biometrical_journal/evidence/build_tables_figs.py    # LaTeX tables and three figures
```

**2. Repeat the final re-analysis from the saved results (about a minute).** The commands are in [`december_experiments/round2/README.md`](december_experiments/round2/README.md). On our Windows laptop, all 27 result tables they write matched the saved ones.

**3. Run the tests and a tiny simulation (a minute or two).**

```bash
python -m pytest                              # 92 tests
python scripts/run_scenario.py --smoke
```

**4. Run the simulations again.** Times are for 14 parallel workers on a Ryzen 7 7735HS.

```bash
python scripts/run_grid.py --workers 14       # 50 scenarios, 14,000 repeats, about 21 hours
python scripts/review_run.py --workers 14     # 30 scenarios, 9,000 repeats, about 17 hours
```

Finished repeats are saved one by one and skipped next time, so with the saved results in place these commands have nothing left to do. To start fresh, move `results/full` and `results/review` away first. The remaining steps are in Section 7 of [`RESULTS.md`](RESULTS.md), and the December experiments are described in [`december_experiments/REPRODUCE.md`](december_experiments/REPRODUCE.md).

Each repeat depends only on the settings and its own number, so a single one can be re-run and compared.

## What is where

| Folder | Contents |
|---|---|
| `src/restest/` | the simulator, the six methods, validation and monitoring code |
| `configs/` | every setting; `base.yaml` has the defaults and `grid.yaml` the 50 scenarios |
| `scripts/` | run the simulations, then build the tables and figures |
| `tests/` | 92 tests, including checks that no method can see the future |
| `notes/` | the analysis plan, dated decisions, parameter sources, and lessons from an earlier project |
| `results/` | `full` (main run), `review`, `harmonised` (common alarm rules), `truth_cohorts`, `pilot`, `utility`, `revision2` |
| `december_experiments/` | the later experiments: frozen code, plans, raw results, and the final re-analysis in `round2/` |
| `paper/biometrical_journal/` | source tables, number checks and figures behind the manuscript, which is not included |

`december_experiments/file_manifest_sha256.csv` lists a checksum for every file in the last two folders.

## Cite and reuse

Use the "Cite this repository" button on GitHub, or [`CITATION.cff`](CITATION.cff). Code is under the [MIT licence](LICENSE). Synthetic data, results and documentation are under [CC BY 4.0](DATA_LICENSE.md).

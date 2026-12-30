# E6 preparation checkpoint — 22 December 2026

Prepared the six-scenario extension from the director's E6 guide and the proposed E6 plan. The new code calls the existing E5 engine without changing it. The running E5 source signature is unchanged.

| Scenario group | N | K | Event proportion |
|---|---:|---:|---:|
| Core / no-creatinine-signal bridge | 400 | 40 | 10% |
| Core / no-creatinine-signal | 800 | 80 | 10% |
| Core / no-creatinine-signal | 1600 | 160 | 10% |

50 pilot replicates per scenario = 300 new replicates, after E5 completion and report review. The pilot runner defaults to two workers to reduce memory pressure. No E6 simulation has launched.

Four targeted tests passed: scenario design, refusal to run without completed E5, directional-call accounting (including inconclusive intervals), and uncertainty for proportions. No large-N runtime or memory verification yet. The reporting program separates E5 full results from E6 pilot results; uses exact binomial intervals and MCSE; and records the 80% benchmark by pair, reference target, validation strategy and monitoring protocol. No exact type-I error claim is made from absence of a creatinine signal. It does not conclude universal minimum events or clinical accuracy. Pilot results are explicitly tagged as pilot only.

## Run after E5 finishes and the authors review the full report
Copy included files to matching paths in the correct repository, after previous E5 checkpoints. Use the locked Python 3.11.9 environment. Example from repository root:

    python scripts/run_e6.py --e5 /path/to/phase2/e5_full --out results/e6_pilot --workers 2 --approved-pilot
    python scripts/report_e6.py --e5 /path/to/phase2/e5_full --run results/e6_pilot

The first command refuses to run without a successful E5 exit file, 3500 expected files, and the E5 full report. It tracks source/config signature and permits --resume only for matching output. Do not run a full E6 simulation without separate approval. No original GitHub or Overleaf files changed remotely.

AI assistance: ChatGPT drafted and implemented preparation scripts, targeted tests and reporting rules; authors must review before interpreting results. New 10% prevalence and bridge/negative-control design were proposed and approved for preparation, not clinical estimates. The E5 and Phase 1 limitations remain open.

# E1 generator audit — 23 December 2026

Development only, 10 replicates for each K and each of two paired sparse, triggered diagnosis designs (one-generation reactive retest vs no reactive retest). Exact event counts checked and the paired event IDs/onsets are identical. The model-fitting E1 comparison is still in progress.

All event-level outputs: 750 events per design across K (50, 100, 200, 400), 1,500 total records. The exposure-adjusted visit density in the last 30 observable days before diagnosis relative to days 31–60 is:

| K | Reactive | No retest | Median lag days (both) |
|---:|---:|---:|---:|
|5|0.873|0.822|24.63|
|10|0.772|0.713|24.08|
|20|0.901|0.826|22.99|
|40|0.861|0.803|22.75|

The reactivity raises the ratio relative to the sparse-triggered control but fails the director's >1 gate in all four cells. Matching onset and diagnosis lag quartiles indicates no aggregate shift with this specific one-generation retesting policy in the pilot; verify exact pair-level differences (not solely equal medians). Tests confirm retesting cannot delay diagnosis. A potential reason is declining scheduled visit intensity after transplant and the sparse schedule with a short prodrome. Do not imply clinical authenticity or that this mechanism reproduces a stronger clinician response, and do not tune the model simply to force the gate to pass. Author decision needed on retaining this as a documented low-reactivity stress scenario versus specifying a stronger reactive follow-up mechanism *before* another run; the original pilot is retained and reported if a stronger scenario is added.

Sources: e1_generator_only/event_diagnostics.csv, replicate_diagnostic.csv, log; code bj_extensions/scripts/bj_e1_generator_audit.py.

Pair-level verification: 0/750 paired event diagnosis days differed. The primary pilot retests did not change simulated diagnosis timing for these seeds. This is a negative finding, not evidence that a clinician response cannot change timing.

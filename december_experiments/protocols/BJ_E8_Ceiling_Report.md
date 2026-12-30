# E8 all-event ceiling audit — 23 December 2026
Core independent synthetic scenario test cohorts, all retained event patients with inverse-sampling weights. The deterministic oracle A is first integer day before diagnosis that the noise-free prodrome crosses 2× within-patient noise SD. B_ideal is the first scheduled draw on/after A with the underlying prodrome at that level. B_observed is the first observed creatinine threshold crossing on/after A, relative to an oracle-known baseline and drift (measurement noise and excursions remain). The latter is not purely physiological. Also record the noisy oracle from onset (can cross before A); do not conflate it with detection of the deterministic threshold. Neither is a clinically deployable method, nor a mathematically absolute ceiling on any prognostic algorithm.

| K | A defined | B_ideal defined | B_observed on/after A defined | Ideal headroom*, days |
|---:|---:|---:|---:|---:|
|5|98.1%|41.8%|34.2%|4.24|
|10|98.3%|43.2%|33.1%|4.23|
|20|98.3%|42.0%|34.4%|4.21|
|40|98.0%|43.1%|35.3%|4.53|

* Mean among events with B_ideal defined. Do not generalise to all events.

Restricting each triplet to the same B-defined denominator:
| K | Onset → A → B_ideal → diagnosis, interval means | Onset → A → B_observed → diagnosis, interval means |
|---:|---|---|
|5|8.43 / 2.79 / 4.24|8.31 / 3.30 / 3.95|
|10|8.39 / 2.89 / 4.23|8.24 / 3.40 / 4.02|
|20|8.64 / 3.09 / 4.21|8.48 / 3.58 / 3.95|
|40|8.49 / 2.64 / 4.53|8.43 / 3.11 / 4.22|

The noisy onset-restricted oracle crosses before A in approximately 10–13% of all event patients (including A-defined pairs only in numerator). This illustrates why the ideal physiological and actual noisy signals must be separated. Absence of B is not zero lead and is reported separately. Core test cohorts are finite synthetic reference distributions, not clinical observations. The per-method E8 monitoring-start sweep and per-caught alarm/headroom comparisons remain pilot computations.

Files: e8_ceiling/all_event_ceiling.csv, all_event_ceiling_summary.csv, scripts/bj_e8_ceiling_audit.py. The initial import failure was repaired in the standalone audit only; no frozen active runner changed.

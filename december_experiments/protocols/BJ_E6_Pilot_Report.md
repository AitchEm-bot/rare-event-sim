# E6 pilot checkpoint — 22 December 2026

## Completion and scope

E5 full results were retained unchanged. The approved E6 pilot completed six new fixed-10%-event-proportion scenarios, 50 replicates each (300 total). This is a post hoc simulation extension, not a new clinical study. No full E6 scaling was authorised.

- 8,400 E6 comparison records, 8,400 defined intervals, minimum 1000/1,000 defined bootstrap draws.
- 546 grouped summaries across E5 and E6, with split-trained and full-refit reference targets separate.
- Four workers, locked Python 3.11.9 dependencies, no changes to the E5 engine or frozen E6 analysis settings.

```
Elapsed 3216.5s; failures=0
```

## Fixed-prevalence core curve — headline descriptive comparisons

Correct-direction decisive calls / nonzero independent reference differences. Inconclusive intervals are non-successes. K20 is E5 (500 replicates); K40–160 are E6 pilots (50 per row). Percentages and exact 95% binomial intervals describe Monte Carlo uncertainty, not clinical validity.

| Pair / protocol | K | Correct decisive | 95% interval | Coverage | Mean reference difference | Mean detector/CUSUM burden |
|---|---:|---:|---:|---:|---:|---:|
| hybrid-lr / landmark | 20 | 4.6% | 2.9%–6.8% | 85.6% | +0.010 | — |
| hybrid-lr / landmark | 40 | 12.0% | 4.5%–24.3% | 84.0% | +0.010 | — |
| hybrid-lr / landmark | 80 | 8.0% | 2.2%–19.2% | 94.0% | +0.009 | — |
| hybrid-lr / landmark | 160 | 26.0% | 14.6%–40.3% | 78.0% | +0.006 | — |
| lr-calendar / landmark | 20 | 10.4% | 7.9%–13.4% | 86.6% | -0.024 | — |
| lr-calendar / landmark | 40 | 2.0% | 0.1%–10.6% | 92.0% | -0.011 | — |
| lr-calendar / landmark | 80 | 2.0% | 0.1%–10.6% | 96.0% | -0.001 | — |
| lr-calendar / landmark | 160 | 0.0% | 0.0%–7.1% | 96.0% | +0.005 | — |
| lr_d14-cusum / fitted | 20 | 1.8% | 0.8%–3.4% | 77.6% | +0.035 | 0.502/0.493 |
| lr_d14-cusum / fitted | 40 | 12.0% | 4.5%–24.3% | 88.0% | +0.045 | 0.493/0.488 |
| lr_d14-cusum / fitted | 80 | 16.0% | 7.2%–29.1% | 92.0% | +0.045 | 0.481/0.483 |
| lr_d14-cusum / fitted | 160 | 42.0% | 28.2%–56.8% | 92.0% | +0.050 | 0.481/0.483 |
| lr_d14-cusum / oof | 20 | 1.8% | 0.8%–3.4% | 72.8% | +0.035 | 0.528/0.493 |
| lr_d14-cusum / oof | 40 | 12.0% | 4.5%–24.3% | 82.0% | +0.043 | 0.494/0.488 |
| lr_d14-cusum / oof | 80 | 10.0% | 3.3%–21.8% | 84.0% | +0.046 | 0.485/0.483 |
| lr_d14-cusum / oof | 160 | 44.0% | 30.0%–58.7% | 92.0% | +0.051 | 0.485/0.483 |

## Gates and limitations

- Correct directional decisive rate at or above 80% in 9/252 E6 pilot summary cells. This is not a universal event minimum. All nine were CV detector–CUSUM comparisons in the K160 no-creatinine-signal arm; all failed the mean alarm-burden gate. No core cell reached 80%. Only one of the nine had an exact interval wholly at or above 80%, and it also failed burden matching. Pilot correct-decision proportion MCSE reached 0.0705. For the primary core CV common-run study-window monitoring comparisons at K160, fitted/OOF correct-decision rates were 42%/44%, with CUSUM burden 0.483 (below its 0.49–0.51 gate). These are not equal-burden comparative superiority results.
- Both mean burden gates passed in 20/216 E6 monitoring summary cells; the same fitted-test burden may appear in several estimand cells. The mean gate does not establish matching per replicate or risk calibration.
- E6 conditional interval coverage range: 42.0%–100.0%. Coverage refers to finite independent synthetic reference estimates.
- No-creatinine-signal arms: 126 summary cells. Removal of one signal does not imply zero difference for every method; use the directional and false-superiority rates in the tables, not formal Type I error.
- Pilot replicate count is below the director’s 250+ target and does not support a definitive trend or comparative claim ladder. A claim ladder may describe computational feasibility; risk calibration and lead-time case series need separate evidence (E8 for lead time).

## Files and next decision

- `decision_rates.csv`: complete directional, coverage and negative-control metrics with MCSE and exact binomial intervals.
- `fixed_prevalence_curve.csv`: fixed 10% curve, separated from E5’s varying prevalence.
- `descriptive_estimates_regret.csv`: means, MCSE, bias, interval width, regret and realised burdens for each reference target.
- `exploratory_thresholds.csv`: smallest tested event count reaching the point benchmark and interval benchmark by method and estimand; not a confirmed sample-size recommendation.
- `headline_fixed_prevalence.csv`: focused primary-estimand view.

Author review and separate approval are required before scaling. No manuscript or GitHub changes; exact cross-platform replay of the original study and E5 precision limitations remain open. AI assistance: ChatGPT ran the frozen pilot and created descriptive summary/archive; scientific interpretation and decisions remain with the authors.

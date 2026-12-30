# Reference verification — 23 Dec 2026
Director-flagged citations and new comparators, metadata checked from publisher/PubMed. Not an audit of all existing bibliography entries.

| Reference | Verified identifier | Use / caveat |
|---|---|---|
| Boulesteix, Lauer, Eugster 2013, PLOS ONE 8:e61562 | https://doi.org/10.1371/journal.pone.0061562 | Neutral comparisons. Do not claim demonstrated neutrality. |
| Boulesteix, Baillie, Edelmann, Held, Morris, Sauerbrei 2024, Biometrical Journal 66:e2400031 | https://doi.org/10.1002/bimj.202400031 | BJ special collection editorial. |
| Heinze, Boulesteix, Kammer, Morris, White, Simulation Panel of STRATOS 2024, Biometrical Journal 66:e2200222 | https://doi.org/10.1002/bimj.202200222 | Methods comparison research. |
| Efron, Tibshirani 1997, JASA 92:548–560 | https://doi.org/10.1080/01621459.1997.10474007 | .632+ rule; clustered AUROC adaptation not identical to original. |
| Bates, Hastie, Tibshirani 2024, JASA 119:1434–1445 | https://doi.org/10.1080/01621459.2023.2197686 | NCV MSE; pilot patient-average Brier, not AUROC. |
| Lucas, Saccucci 1990, Technometrics 32:1–12 | https://doi.org/10.1080/00401706.1990.10484583 | EWMA, irregular-draw update separately specified. |
| Hawkins 1987, Journal of the Royal Statistical Society Series D 36:299–316 | https://doi.org/10.2307/2348827 | Self-starting chart; new pilot inspired adaptation. |
| Morris, White, Crowther 2019, Statistics in Medicine 38:2074–2102 | https://doi.org/10.1002/sim.8086 | ADEMP. Existing BibTeX agrees. |
| Collins et al. 2024, BMJ 385:e078378 | https://doi.org/10.1136/bmj-2023-078378 | TRIPOD+AI; add DOI to source. |
| Moons et al. 2025, BMJ 388:e082505 | https://doi.org/10.1136/bmj-2024-082505 | PROBAST+AI; add DOI to source. |
| Pawel, Kook, Reeve 2024, Biometrical Journal 66:e2200091 | https://doi.org/10.1002/bimj.202200091 | Post hoc favourable selection; existing DOI agrees. |
| Benning et al. 2026, Frontiers in Immunology 17:1739104 | https://doi.org/10.3389/fimmu.2026.1739104 | Directly verified adjusted HR 2.40 (95% CI 1.25–4.60) for high tacrolimus IPV >=30% and biopsy-proven rejection within three years. Exposure measured days 90–180. Applying HR as first-year risk multiplier, including earlier events, is a simulation assumption, not a validated conversion or causal effect. |
| Bromberg et al. 2024 | https://pmc.ncbi.nlm.nih.gov/articles/PMC11335081/ | Directly checked: no significant elevations in creatinine for ABMR/TCMR relative to nonrejection at measured periods before biopsy. Not universal AUROC evidence. |

Gordon & Smith (1990) bibliographic existence corroborated but publisher DOI not confirmed; mark VERIFY. The 2023 .632+ c-statistic adaptation https://pmc.ncbi.nlm.nih.gov/articles/PMC10152625/ requires final metadata check.
Wiley policy verified at https://authors.wiley.com/ethics-guidelines/index.html and https://www.wiley.com/publishing/article/ai-guidelines: disclose substantial AI contributions, purpose, author review and verification; disclose at submission; no AI authorship. Current BJ overview https://onlinelibrary.wiley.com/page/journal/15214036/homepage/productinformation.html supports methods applications, code/data and reproducibility. Current full author guidelines and code/data submission instructions still require review; do not assume 2020 instructions unchanged.
Next: verify all old entries and source claims, name particles, current template. No manuscript edits applied.

Additional checks:
- Perkonoja, Auranen, Virta 2026 (online 2025), Journal of Healthcare Informatics Research 10:1–39, https://doi.org/10.1007/s41666-025-00223-7; exact metadata matches stored BibTeX. Relevance is methods and evaluation of synthetic longitudinal data.
- Belčič Mikič & Arnol 2024, Diagnostics 14:2482, https://doi.org/10.3390/diagnostics14222482; matches source. Context only, not evidence of our models' clinical performance.
- Lee et al. 2026, J Clin Med 15:5336, https://doi.org/10.3390/jcm15145336; title and DOI checked; cannot retrieve full article through current search path. Do not claim precise exponential hazard or timing scale was estimated from Lee; assumed shape.
- Smith & West 1983 Biometrics 39:867–878: https://pubmed.ncbi.nlm.nih.gov/6367844/; manuscript already cites their Kalman-filter renal transplant application. Trimble et al. 1983 BMJ computer detection study: authors/title checked in full-text PDF https://www2.stat.duke.edu/~mw/MWextrapubs/Trimble1983.pdf. Historical context is directly relevant; no new-clinical-method claim.
- Knapp et al. 1979 BMJ 1:75–77 https://doi.org/10.1136/bmj.1.6156.75; title and DOI match.
- KDIGO 2009 complete transplant-recipient guideline, chapter 8, directly supports weekly creatinine in months 2–3, fortnightly in months 4–6 and monthly in months 7–12. Cite full guidelines if the 2010 summary is not equally explicit: https://kdigo.org/wp-content/uploads/2022/09/KDIGO-2009-Transplant-Recipient-Guideline-English.pdf. It is a schedule source, not asserted contemporary individualized clinical guidance.
- 2020 OPTN/SRTR annual kidney report exists (https://srtr.hrsa.gov/adr/2020/), with age/induction stratified first-year acute rejection curves; the specific pooled "about 7%" statement remains unverified from retrieved material. Safer to use a correctly attributed age-specific/range figure or simply note rare events until exact aggregate verified.

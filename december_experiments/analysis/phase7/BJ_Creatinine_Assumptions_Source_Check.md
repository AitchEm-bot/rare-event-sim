# Creatinine generator assumptions — source verification

Checked 23 December 2026; no change to frozen parameters or manuscript.

| Citation | Verified findings / scope |
|---|---|
| Carobene et al., Clin Chem 2017;63:1527–1536. https://doi.org/10.1373/clinchem.2017.275115 (PMID 28720681) | 91 healthy volunteers; within-subject biological CV 4.4% enzymatic and 4.7% alkaline picrate, analytical CV 1.1% and 4.4%. Add missing DOI to bibliography. |
| Bandaranayake et al., Clin Chem Lab Med 2007;45:1237–1239. https://doi.org/10.1515/CCLM.2007.256 | Ten healthy subjects, creatinine within-subject variation 6.1%. Not a transplant cohort. |
| Thöni et al., Front Med 2022;9:1009358. https://doi.org/10.3389/fmed.2022.1009358 | Meta-analysis of 37 studies (heterogeneous populations) estimated creatinine biological CV 5.2% (95% CI 4.6–5.8), high heterogeneity; 5.0% after outliers excluded. The eGFR RCV is not interchangeable with a creatinine-change threshold. Their table identifies Ozturk and Biosca studies among outliers/nonhealthy groups; the pooled figure cannot validate a post-transplant first-year generator. |
| Ozturk et al., J Clin Lab Anal 2013;27:438–443. https://doi.org/10.1002/jcla.21625 | 70 patients stable for three years, six samples two months apart. Reported within-subject creatinine biological CV 9.2% and reported creatinine RCV 14.5%. This supports the historical numerical anchor for a 15% comparator, not a first-year clinical alarm rule. |
| Biosca et al., Clin Chem 2001;47:2146–2148. https://doi.org/10.1093/clinchem/47.12.2146 | Published renal-transplant RCV application, metadata verified; full study threshold not verified. |
| Biosca et al., Clin Chim Acta 2006;368:188–191. https://doi.org/10.1016/j.cca.2005.12.018 | Compared long-term stable renal transplant variation with previous short-term study; 40 long-term stable patients 4–7 years post transplant. Relevant corroboration, not independent verification of the paper's 15% rule. |

**Rewrite implication:** The selected log-scale within-patient SD of 0.07 (sensitivity 0.05–0.10) is literature-informed but assumes the combined effect of biological and analytical variation, and should retain an assumption/range tag rather than implying direct estimation in first-year transplant recipients. A 15% two-consecutive-exceedance rule is an experimentally defined comparator inspired by the published 14.5% stable-transplant RCV, not the publication's precise protocol or a clinical recommendation. In matched-burden runs the threshold is recalibrated on development data. Do not cite the Catalan thesis as the sole basis; its exact content remains unverified. No adjustments to already-simulated parameters.

Candidate BibTeX entries and DOI additions will be incorporated after author approval. All numerical claims above are source-derived descriptive findings, not patient advice.

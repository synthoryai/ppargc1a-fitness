# PPARGC1A and changes in aerobic capacity

## Population and endpoint

Did men with larger increases in resting muscle PPARGC1A also have larger gains in mass-relative oxygen uptake? One participant contributes one paired change. A group average cannot answer the question. The internal v02 plan was fixed on 26 December 2026 after an author-attribution correction, before the analysis. It was not publicly preregistered.

[Mulya et al., Fig. 3C](https://pubmed.ncbi.nlm.nih.gov/28349667/) compared RNA fold induction with change in VO₂max after exercise plus diet in older adults with obesity and insulin resistance. This pilot tests transfer to a different population, intervention and RNA scale. The +0.50 target is a planning threshold with no clinical interpretation.

* **Stockholm.** [GSE35661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35661) contains [41 baseline arrays](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE18583) and [24 post-training arrays](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35659) after six weeks of cycling. Exclude the 17 baseline-only Group 2 records. Pair successive odd and even Group 1 numbers in numeric order. Follow-up titles also say “baseline.” The subseries, tissue source and [training methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2886694/) resolve the visit. Match to the parent by accession, title, platform, source and measurements. Use `vo2max per kg`, `vo2 end (l/min)` and `body mass`.
* **São Paulo.** [GSE111551](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111551) describes 18 weeks of running. The muscle deposit supplies 26 resting samples from 13 paired participants, a subset of the larger study. Match the subject number embedded twice in each title and verify the pretraining and posttraining sources. Sort numerically. Use `vo2peak (ml/min/kg)`, `vo2peak (l/min)` and `body weight`.

## Verification boundary

Python uses four public GEO MINiML archives and two retained normalized features. Each bundled row is baseline then follow-up log₂ RNA. No clinical measurements, demographics or sample labels are bundled. The verifier checks CEL filenames and the SHA-256 digest of each original ordered roster of GEO accessions, baseline first within each pair, LF-separated without a trailing LF. The historical evaluation floors were 22 and 12 complete pairs. This release requires all 24 and 13 that passed. [Input hashes](inputs.json) and [frozen results](expected.json) are separate.

Historical processing used one joint RMA per cohort across both visits with [oligo](https://bioconductor.org/packages/oligo/) 1.74.0. Stockholm used all 48 physical HG-U133 Plus 2.0 arrays with the standard design and probeset **219195_at** despite the two deposited platform labels. São Paulo used 26 HTA 2.0 arrays, core transcript cluster **TC04001084.hg.1**. Both map to [Gene 10891](https://www.ncbi.nlm.nih.gov/gene/10891). The run omits scanner checks, probe mapping, intensity processing and RMA. GEO files remain at source under [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).

## Decision and checks

Subtract baseline from follow-up. Use Pearson r between change in log₂ RNA and change in directly reported relative VO₂ (mL/kg/min), separately by cohort. Use the two-sided test against zero and pointwise 95% limits tanh(atanh(r) ± 1.959964 / √(n − 3)). Support requires both r ≥ +0.50, both lower bounds above zero and all single-omission estimates positive. Either upper bound below +0.50 weakens a large reproducible association. Other estimable outcomes are inconclusive. No between-cohort difference was tested.

Prespecified diagnostics include Spearman correlation, leave-one-out range and sign changes, absolute VO₂ change (L/min) with Fisher limits, and mean paired changes with Student t intervals. The retrospective fold sensitivity correlates 2 raised to the log₂ RNA change with reported relative VO₂ change.

Compare 1,000 × absolute uptake / listed kilograms with relative uptake. The discrepancy exceeds 1% at follow-up in 12 of 13 São Paulo records. All 13 repeat baseline mass. The actual denominator is unknown. Stockholm has no discrepancies above 1%. The São Paulo absolute result changes sign, from +0.090 to −0.193. Both intervals include zero. Absolute uptake can also differ in peak versus terminal definition.

Stockholm's upper bound of +0.099 excludes the target. São Paulo's +0.611 permits it. Small samples, measurement error, assay, [biopsy timing](https://www.nature.com/articles/s41467-019-13869-w) and VO₂max versus VO₂peak limit interpretation. A closer test requires comparable exercise, standardized sampling, a common fitness endpoint and visit-specific mass.

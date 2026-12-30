# Muscle PPARGC1A and change in aerobic fitness

The Stockholm data excluded a correlation of +0.50. São Paulo remained inconclusive, and the reported follow-up weights raise a question about the fitness measurement.

[Interactive article](https://synthoryai.github.io/ppargc1a-fitness/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/ppargc1a-fitness/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

We correlated changes in resting muscle PPARGC1A RNA and mass-relative oxygen uptake. Stockholm measured VO₂max after six weeks of cycling with a 24-hour posttraining biopsy. São Paulo measured VO₂peak after 18 weeks of running with a 48-hour biopsy. The original exercise-plus-diet comparison used qPCR fold induction. Our primary calculation uses changes on a log₂ RNA scale.

Changes in resting muscle RNA and mass-relative oxygen uptake correlated at −0.317 (24 participants, 95% CI −0.639 to +0.099) in Stockholm and +0.090 (13, −0.485 to +0.611) in São Paulo. Only the Stockholm interval excludes +0.50. Both intervals include zero. In São Paulo, all 13 listed follow-up weights repeated baseline. Dividing absolute oxygen uptake by the recorded weight gave values more than 1% away from the deposited relative uptake for 12 of 13 participants. We retained the deposited endpoint.

Training, timing, population, assay and exercise endpoints differ, including VO₂max versus VO₂peak. The earlier exercise-plus-diet study is an imperfect comparator. The São Paulo records cannot distinguish a repeated weight entry from another cause of the discrepancy. Visit-specific weights would let us check the denominator.

## Reproduce

**Intermediate-data reproduction** · 24 Stockholm and 13 São Paulo participants

Public metadata are downloaded and linked to normalized expression. The run omits raw CEL normalization and the earlier study’s individual data. The reported relative endpoint is retained even when its denominator cannot be reconstructed.

Inputs include deposited GEO visit metadata and frozen normalized muscle RNA. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/ppargc1a-fitness.git
cd ppargc1a-fitness
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 78.2 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-10 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/ppargc1a-fitness/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

Using absolute oxygen uptake gave −0.295 and −0.193. A retrospective analysis expressing RNA change as a fold ratio gave −0.302 and +0.029 with relative uptake. These sensitivities do not establish a negative association.

Measure weight and absolute oxygen uptake at each visit. Standardize biopsy timing, exercise and RNA scale in a larger cohort.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [Mulya et al. · exercise and diet intervention, Figure 3C](https://doi.org/10.1002/oby.21799)
- [Stockholm · cycling intervention and biopsy timing](https://pmc.ncbi.nlm.nih.gov/articles/PMC2886694/)
- [GSE35661 · Stockholm · baseline and training series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35661)
- [GSE111551 · São Paulo · aerobic training study and endpoint metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111551)
- [GSM3034062 · Example study record · biopsy timing after training](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3034062)
- [Earlier response-stratified training analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3253010/)

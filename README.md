# Economic evaluation of whole-genome sequencing for non-typhoidal *Salmonella* surveillance in Australia

R model accompanying the manuscript *Does genomic surveillance pay for itself? An economic evaluation of whole-genome sequencing for Salmonella surveillance in Australia* (Nghiem S, Mai N, Tran M, et al., on behalf of the AusPathoGen Program partners; under review).

The model compares whole-genome sequencing (WGS) with conventional typing (serotyping; MLVA as a scenario) for national surveillance of non-typhoidal *Salmonella* (NTS), from the perspective of the Australian health system, over a one-year incidence-based horizon. The effect of WGS (an 11.6% reduction in NTS notification rates) comes from a companion difference-in-differences study of Australia's staggered rollout ([Nghiem et al. 2025](https://doi.org/10.1016/j.lanwpc.2025.101592)).

## Running the model

```r
source("CEA_model7_HealthPolicy.R")
```

Requires R (developed under R 4.3.3) and `ggplot2`; `mgcv` is optional (used for EVPPI, with a loess fallback). No external data files are needed: every input is a model parameter defined in Part B of the script, with its source in the comments. Outputs are written to `./Rout/`. With `set.seed()` as supplied, all reported means and percentiles reproduce exactly.

## Outputs (`Rout/`)

| File | Content | Manuscript |
|---|---|---|
| `Table1_parameters.csv` | Model inputs | Table 1 |
| `Table2_health.csv` | Illnesses, hospitalisations or ED-treated illnesses, deaths, DALYs and QALYs averted, by assumed effect | Table 2 |
| `Table3_economic.csv` | Net cost and net cost per illness, DALY and QALY, by scenario (current practice and after transition) | Table 3 |
| `TableA_CE_threshold.csv` | INMB and probability of cost-effectiveness at the reference and upper values; societal perspective | Appendix |
| `TableS1_distributions.csv` | Fitted distributions and realised percentiles | Appendix |
| `TableS2_panelA.csv`, `TableS2_panelB.csv` | Alternative distributions; conservative attribution of the effect | Appendix |
| `TableS3_voi.csv` | Expected value of partial perfect information | Appendix |
| `Figure1.png` – `Figure4.png` | Tornado; cost-effectiveness plane; acceptability curves; EVPI | Appendix |

## Key settings (Part 0 of the script)

- `DEFLATOR` — `"thpi"` (AIHW Total Health Price Index, base case, 2023–24 A$) or `"abs_allgroups"` (sensitivity).
- `PARALLEL_TYPING` — `TRUE` (base case, current practice): WGS runs alongside phenotypic serotyping, so the WGS arm pays for both; `FALSE`: post-transition scenario in which WGS replaces conventional typing.
- `BASE_ISOLATE` — `TRUE` charges typing to notified isolates (base case); `FALSE` charges it to all estimated illnesses (conservative scenario).
- `LAMBDA_PRIMARY` / `LAMBDA_UPPER` — reference value (Edney et al. 2018, inflated to A$34,867/QALY) and upper value (Pichon-Rivière et al. 2023, A$85,519/QALY).

## Version history

Model 7 (this release) adds DALY, hospitalisation and death outcomes (Gibney et al. 2014) and recasts the main results as a cost-consequence table. The change log for earlier versions is in the script header.

## Funding

Medical Research Future Fund Genomics Health Futures Mission — Pathogen Genomics grant (FSPGN00049).

## Licence

Code released under the MIT licence (see `LICENSE`).

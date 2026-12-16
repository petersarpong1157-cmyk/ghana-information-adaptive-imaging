# Ghana information-adaptive imaging: synthetic mathematical benchmarks

Release candidate: 0.1.0-rc1. Companion code for a manuscript submitted to OPSEARCH on December 16, 2026.

## Scope

This repository accompanies *Budget-Constrained Information Acquisition for Equity-Aware Mobile Diagnostic Imaging Allocation under Correlated Infrastructure Uncertainty*.

The package contains seven synthetic R implementations and 23 reference CSV tables. It does not contain Ghana facility data, clinical optimization records, frozen clinical policies or the Stage 10E mixed clinical/synthetic benchmark.

## Execution

Use R and its standard packages. From the repository root:

```sh
Rscript --vanilla run_synthetic.R
```

The runner creates a temporary workspace, executes the seven stages in separate R processes and reconciles 23 tables with the bundled references. Numeric tolerance is 1e-9 times max(1, abs(reference)); machine-dependent timing columns are excluded. The reference timings are descriptive, not performance guarantees.

| Stage | Purpose | Reference tables |
|---|---|---:|
| 02A | Exact information benchmarks | 4 |
| 02B | Complementarity analysis | 5 |
| 03A | Higher-order information and counterexamples | 3 |
| 03B | Certified information search | 2 |
| 03C | Block-relaxation bounds | 2 |
| 04A | Selective block search | 2 |
| 04B | Larger benchmarks | 5 |

## Validation and integrity

The standalone local release candidate passed all seven scripts and all 23 table comparisons. The complete study separately reproduced designated private statistical and frozen-policy outputs (10 scripts and 33 tables in total). These checks are not independent cross-platform or end-to-end clinical reproduction.

`MANIFEST_SHA256.csv` records the byte sizes and SHA-256 fingerprints of the packaged files, excluding the manifest itself. `Code_Provenance.csv` identifies the validated source copies.

## Rights and citation

The repository is publicly posted at the corresponding author's request. No open-source license is granted by this candidate. Software authorship metadata and licensing remain subject to confirmation; clinical data redistribution rights and full portability are unresolved. See `CITATION.cff` for provisional software citation metadata. The manuscript has been submitted as a Theoretical Article; editorial assignment, peer review and acceptance are not confirmed.

Software archive DOI supplied by the corresponding author: https://doi.org/10.5281/zenodo.25282308 (public availability not independently confirmed). The original software snapshot is preserved at commit `b20c4d8fd2a24a1ef72ac818defc2878b4438ad4`. This documentation update does not change the validated code or numerical references.

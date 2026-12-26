# Soil assay decision audit — R09
**Research release, 26 December 2026.** A reproducibility and decision-audit dashboard, not a field safety or regulatory certification tool.

- R09 adds the boundary-dominance/interchange theorem, a cheap direct worst-target certificate, a fully matched USGS natural-surface cohort (20 specimens, eight metals), and cross-method Fe/Mn sensitivity.
- 3,395 eligible measured records, 3,359 evaluated in 38 distinct frames; only permission-cleared frame aggregates are displayed. The 33 dashboard frames include overlap-only variants. No restricted raw data, sample IDs or private lists are published.
- 648/648 nominal numerical brackets closed to 1e-5; 161/648 robust closed, mean robust gap 8.0943 → 6.0772 percentage points. 487 robust cases remain open. 72 matched jobs/method and 12 serial sensitivity jobs/method; the requested wall-clock cap is not identical realized time.
- New surface data source: USGS Open-File Report 2009–1219, DOI 10.3133/ofr20091219, tables 10 & 11b. Original PDF download blocked, numerical indexed tables recovered and exact ID/depth checked. Natural-background cohort, not a contaminated-site trial.
- 126 source-budget-share pilot cases; 228 finite empirical boxes, 192 contained, zero certified strict or paired switches. Not a claim of prospective probability coverage.
- Direct measured-box sensitivity is retrospective (known chemistry), not a deployment certificate. All numerical results are floating-point brackets; no claims of every robust optimum exact.

[Versioned interactive dashboard](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/R09/)

Original Python scripts use the earlier R06–R08 modules and the controlled author-review archive. Public aggregates are reproducible from the archived evidence. To verify the application locally: `node R09/code/test_app.js R09/index.html`. The public files contain no protected record-level data. Authors must resolve controlled-source permissions before journal submission.

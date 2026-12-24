# R04 — Climate-Conditioned Soil-Metal Screening
Research release 25 December 2026, manuscript under author review. Parent: [Environments 13(11), 627](https://doi.org/10.3390/environments13110627). The prior [R03](../R03) Portuguese climate-source audit and [R02](../R02) Jordanian analysis are preserved.

## Scientific contribution
For any finite positive integer rank-score matrix, the family of cardinality-k sets satisfying normalized maximin threshold t is described exactly by integer row-sum thresholds ceil(t D_s). Strict improvement over rational candidate q is equivalent to all cutoffs floor(q D_s)+1. Retrospective chemical envelopes minimize and maximize the target sum on the optimal family and on the family within 0.01 absolute proxy points. No chemical data enter policy selection; chemical endpoints are audit-only. Numerical HiGHS strict-infeasibility checks and extrema are not formal proof certificates; exhaustive integer enumeration independently verifies seven tractable frame–budgets. Witness feasibility is checked exactly in integer arithmetic.

## New input provenance
- Ouyang, Tang & Li (2022), [Yunfu pyrite mine, Mendeley Data V1](https://doi.org/10.17632/cth5f4f6dw.1), CC BY 4.0. Original 36,343-byte workbook "Magneitc praoperties-53 samples.xlsx", SHA-256 14e848baa0bb1303b99579c7628290ff976a088e3caa0796ee1e9732a7ae8d2c, source file metadata under data/. 53 distinct IDs (14 north / 14 east / 25 south); 5 summary rows per sheet excluded. Five rank scenarios KLF, ARM, SIRM, HIRM and IRM20; six fully observed chemical endpoints Cr, Co, Ni, Cu, Zn and Pb in mg/kg. Fe2O3 as archived percent is not a primary elemental endpoint.
- Paltseva & Ferre (2026), [Louisiana soil profiles, Mendeley Data V1](https://doi.org/10.17632/4schkm34hg.1), CC BY 4.0. Original 42,957-byte workbook "Magnetic Properties and Trace Metal Concentrations in Louisiana Soil Profiles.xlsx", SHA-256 6a1f1c337100cb21aebc5e6eda55a6d583d4c00e7c6ba72368e46136a0cfd51a. 72 horizons clustered in 13 source-labelled groups; shallow sensitivity is first horizon at zero depth per group, not independent. Four rank scenarios mass susceptibility, NRMnorm, saturation moment/mass and remanent moment/mass. Primary Cr, Mn, Fe are complete. Cu (19), Zn (2), As (6), Pb (3) have <LOD values and remain source-coded, not imputed or used for primary targets.
- GEMAS Portugal: the exact R03 subset and frozen source-scenario score table, with historical 40,320 monthly climate records; R03 describes source licenses and acquisition. Portugal_all and Portugal_matched overlap, and ERA5 and TerraClimate v1.1 have shared lineage.
- No sample coordinates in the new workbooks; no fabricated spatial origin or climate values. The new tests concern measured magnetic scenarios, not transfer of climate exposure.

## Results
20 frame–budgets, 120 primary target-budget comparisons, 480 extreme-list optimizations. 516,979 lists independently enumerated in seven frame–budgets. Replayed 1,757 integer-score entries and all 480 witness retentions (maximum discrepancy 1.11e-16). All-optimal comparisons: 78 universally favor magnetic, 41 favor robust, one unresolved. Within one percentage point of proxy optimum: 49, 14, 57. At 25% budget all nine Portuguese targets favor magnetic against all optimum lists in both frames; at one-point slack, 9/9 and 8/9 losses remain strict. At k=20 Yunfu Zn near-optimal retention spans 56.50–98.25%. Louisiana k=18 Mn equal-optimal range is 65.59–73.20%. The means of target-specific extrema are separable outer bounds, not sharp mean-utility extrema. These are finite historical-table counts, not independent tests, not current soil quality, climate causality, or prospective validation.

## Reproduce
From R04:
    python -m pip install -r requirements.txt
    python -m zipfile -e data/portugal_monthly.zip data
    python analyze_r04.py
    python verify_r04.py
    python build_app_r04.py
    python build_figures_r04.py
No source-network access is needed. Frozen licensed originals, exact prior score matrix, and inputs included. The solver may return a different chemistry-blind maximizer, so the all-optimal envelopes—not an arbitrary tie choice—are the main scientific result. For full R03 raw climate acquisition traces see its release. The R04 verification separately reconstructs the Portuguese rank scores from the frozen monthly inputs.

## Data and code
Newly written code CC0 1.0; source workbooks and derived source records CC BY 4.0 with attribution as above. Prior data retain source licenses. Private manuscripts and unrelated data are not published.
- [Interactive explorer](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/)
- results/chemical_envelopes.csv: all target-specific extrema, witness IDs, scalar magnetic tie ranges, and universal preference.
- results/proxy_certificates.csv: exact rational score and strict-improvement infeasibility status; numerical solver result, not a formal certificate.
- results/independent_replay.json and exhaustive.json: independent score/witness replay and full enumeration counts.

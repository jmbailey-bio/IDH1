# IDH1 Verified AI Target-Triage Audit (Mutant *IDH1* in Glioma, AML & Cholangiocarcinoma)

Not yet passed internal AI review.

Reproducible multi-modal translational oncology audit uniting foundation perturbation model auditing (`CellGemma`), three-lineage Broad DepMap CRISPR essentiality (`N = 1,208`), four human *IDH1*-mutant bulk RNA-seq cohorts (`N = 80`: `GSE232312`, `GSE264723`, `GSE264632`, `GSE146503`), globally and strictly indication-stratified OpenFDA FAERS pharmacovigilance (`N = 21.05M` global; `20,366` strict glioma; `66,005` strict AML; `9,546` CCA) with mutually exclusive (disjoint) active comparators, strictly indication-stratified exact two-sided Fisher DDIs, and full untruncated 2025–2026 FDA labels (`VORANIGO`, `TIBSOVO`, `REZLIDHIA`), nine `2.05–3.00 Å` human mutant-IDH1 intact biological homodimer crystal SASA/partner-chain ablation and exit-vector clearance analyses (`6VEI`, `6ADG`, `8T7O`, `6U4J`, `7PJN`, `36UJ`, `6B0Z`, `8T7N`, `6IO0`), and offline-reproducible RDKit + RCSB CCD exit-atom and CIP stereochemical validation of six mutant-IDH1 PROTACs.

**Author:** Jacob M. Bailey (`Independent Researcher`) — [jacob.michael.bailey@gmail.com](mailto:jacob.michael.bailey@gmail.com) | ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772) | **Zenodo DOI:** [10.5281/zenodo.24914088](https://doi.org/10.5281/zenodo.24914088)

## Key Findings

1. **Neomorphic Non-Addiction vs. Lineage Survival Splits (Broad DepMap `N = 1,208` & 4 GEO Cohorts `N = 80`):** Acute *IDH1* CRISPR dependency is `0.0%` across CNS/diffuse glioma (`0/71`), AML (`0/32`), and biliary tract (`0/35`: `28` IPNB, `6` ICPN, `1` mixed HCC–iCCA; `gnomAD LoF o/e = 0.716`), while `BCL2` is AML-restricted (`28.1%` vs. `0.0%` CNS/biliary) and solid tumors depend on pan-essential survival axes `BCL2L1` (`80.3%`/`91.4%`), `GPX4` (`81.7%` CNS), `DNMT1` (`73.2%`/`68.6%`), and `MCL1` (`67.6%`/`51.4%`). Human RNA-seq refutes CellGemma's mitotic hallucination (`+AURKA/+CENPA/+CDC20` → suppressed under basal AG-120), validates `GFAP`/`SOX10` glial maturation and basal plus IFNγ-co-stimulated `cGAS–STING–ISG15–CXCL10` innate tumor immunity (incremental shifts above IFNγ alone: `CXCL10 +6.71**` in `MGG152`, `STING1 +3.44**` in `SNU1079`), and exposes compensatory solid-tumor `MCL1`/`BCL2L1` survival surges.
2. **Glioma/AML/CCA-Stratified OpenFDA FAERS, Disjoint Comparators & Stratified DDIs:** Strictly inside glioma (`N = 20,366`, excluding generic brain neoplasms), vorasidenib (`N = 250`) dominates Broad DILI (`50.40%`, `ROR 17.84`; disjoint `OR = 88.10`, `p = 1.73e-20` vs. glioma ivosidenib and `OR = 19.32`, `p = 3.10e-85` vs. temozolomide) and Severe Liver Injury (`31.60%`, `ROR 15.81`; of `99` global severe reports, `34` coded 100%-EU/FR/CH `HEPATIC CYTOLYSIS`, leaving `65` without cytolysis [`46` glioma], while `66` [`47` glioma] carried ≥1 other qualifying severe-DILI PT because `1` coded both `HEPATIC CYTOLYSIS` and `HEPATITIS`) with `0.0%` (`0/220`) global DILI mortality, anchored clinically to `VORANIGO` §5.1 onset (`median 57 days`, range `1–1,049 days`, biweekly LFTs for the first 2 months then monthly through the end of treatment year 2; FAERS explicit `drugenddate` median `76.0 d` vs. `receiptdate` `157.0 d`), while refuting global seizure confounding (`ROR 8.24 → 1.18 [0.76–1.83]`; disjoint `OR = 1.11`, `p = 1.000` NS vs. ivosidenib; `OR = 1.47`, `p = 0.102` NS vs. temozolomide) and showing that global AED co-reporting DILI enrichment (`OR = 2.38`, `p = 2.00e-05`) attenuates to borderline non-significance strictly inside glioma (`58.16%` vs. `45.10%`, `OR = 1.69`, `p = 0.0523` NS). Inside strict AML (`N = 66,005`, excluding CML) and CCA (`N = 9,546`), ivosidenib drives QTc prolongation (`ROR 4.52`/`15.50`; `0/77` TdP), amplified strictly inside AML by QTc co-drugs (`OR = 5.04`, `p = 9.93e-08`) and azole CYP3A4 inhibitors (`OR = 4.22`, `p = 6.80e-06`), alongside AML Differentiation Syndrome (`ROR 9.36`; global all-cause death flag `31/100 [31.0%]`, AML report-level `27/87 [31.0%]`; strictly AML-stratified AZA/VEN `DS OR = 2.02`, `p = 2.24e-03`, neutropenia `OR = 6.97`, `p = 2.63e-23`).
3. **Homodimer-Interface Entombment Trap, Exit-Vector Clearance & Offline CIP-Verified IDH1 PROTACs:** Partner-chain ablation and outward exit-vector auditing across nine `2.05–3.00 Å` biological homodimers show vorasidenib (`6VEI`/`6ADG`) is entombed at `0.7–0.9%` total SASA (`C13` `0.0%` intact dimer vs. `89.4%`/`80.9%` monomer mirage), while olutasidenib `6U4J C3` (`26.2%` SASA, `25` lysines) confronts a `2.51–2.78 Å` `A:ASP279` direct clash along its rigid outward vector—elevating `6B0Z` IDH305 (`C26` `72.2%`, `4.05–4.63 Å` clearance), `7PJN` `S280F`-active safusidenib (`C21` `30.0%`, `3.93–4.09 Å`), July 2026 covalent `Cys269` LY3410738 (`36UJ` `C18` `87.2%`, `5.50–5.80 Å`), and `8T7O` ivosidenib (`C18` `96.3%`, `4.31–5.25 Å`) as sterically cleaner portals. Six offline CCD- and CIP-verified `BasN = 0` PROTACs (including exact `trans-(2S,3S)` `IDH1-PROTAC-5/6`, exact `(S,R,S)` VH032 VHL `IDH1-PROTAC-2/4/6`, and compact `737.22 Da` benchmark `IDH1-PROTAC-3`; `737.22–1069.56 Da`, `MPO* 1.00–2.68`) highlight peripheral AML/CCA suitability vs. intact Grade 2 glioma BBB constraints (and disclose Wager CNS-MPO saturation above `500 Da / 120 Å²`).

## Repository Contents

| File | Description |
|---|---|
| `IDH1_Verified_AI_Target_Triage_Preprint.md` / `.pdf` | Full typeset preprint manuscript & 300-DPI PDF |
| `depmap_idh1_analysis.py` → `depmap_idh1_codependencies.csv` | Broad DepMap 3-lineage CRISPR essentiality & correlation audit |
| `geo_idh1_audit.py` → `geo_idh1_audit_results.csv` | 4-cohort human *IDH1*-mutant bulk RNA-seq audit (`N = 80`) |
| `faers_idh1_analysis.py` → `faers_idh1_results.csv` | Global + Glioma/AML/CCA FAERS disproportionality, disjoint comparators, stratified Fisher DDIs, case severity & 2025–2026 label audit |
| `pdb_idh1_structure_sasa.py` → `idh1_pdb_sasa_summary.csv`, `idh1_pdb_lysines.csv` | 9-crystal `2.05–3.00 Å` biological homodimer contact, partner ablation, exit-vector clearance & 160-pt Shrake–Rupley SASA audit |
| `validate_idh1_protacs_rdkit.py` → `idh1_protac_candidates.csv`, `figures/Figure4_IDH1_PROTAC_2D_Structures.png` | Offline RDKit validation, embedded RCSB CCD exit-atom & CIP stereochemical assertions & uniformly scaled 2D structures |
| `make_idh1_figures.py` → `figures/Figure1_IDH1_DepMap_and_GEO_Audit.png`, `figures/Figure2_IDH1_Stratified_FAERS_Forest_Plot.png`, `figures/Figure3_IDH1_3D_Homodimer_and_PROTAC_Map.png` | 300-DPI publication figures dynamically loaded exclusively from tracked CSVs |
| `build_pdf.py` | Headless Chrome HTML-to-PDF compiler |

## Reproduction

```bash
uv run --python 3.12 --with certifi python depmap_idh1_analysis.py
uv run --python 3.12 --with certifi --with pandas --with numpy --with scipy python geo_idh1_audit.py
uv run --python 3.12 --with certifi --with scipy python faers_idh1_analysis.py
uv run --python 3.12 --with certifi python pdb_idh1_structure_sasa.py
uv run --python 3.12 --with rdkit --with pillow python validate_idh1_protacs_rdkit.py
uv run --python 3.12 --with matplotlib --with numpy python make_idh1_figures.py
uv run --python 3.12 --with markdown python build_pdf.py
```

## License

MIT License (see `LICENSE`).

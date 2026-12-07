# IDH1 Verified AI Target-Triage Audit (Mutant *IDH1* in Glioma, AML & Cholangiocarcinoma)

Reproducible multi-modal translational oncology audit uniting foundation perturbation model auditing (`CellGemma`), three-lineage Broad DepMap CRISPR essentiality (`N = 1,208`), four human *IDH1*-mutant bulk RNA-seq cohorts (`N = 80`: `GSE232312`, `GSE264723`, `GSE264632`, `GSE146503`), globally and indication-stratified OpenFDA FAERS pharmacovigilance (`N = 21.05M` global; `32,272` glioma; `144,002` AML; `9,546` CCA) with exact two-sided Fisher DDIs and full untruncated 2025–2026 FDA labels (`VORANIGO`, `TIBSOVO`, `REZLIDHIA`), nine `2.05–3.00 Å` human mutant-IDH1 intact biological homodimer crystal SASA/partner-chain ablation analyses (`6VEI`, `6ADG`, `8T7O`, `6U4J`, `7PJN`, `36UJ`, `6B0Z`, `8T7N`, `6IO0`), and RDKit + programmatic RCSB CCD exit-atom validation of six mutant-IDH1 PROTACs.

**Author:** Jacob M. Bailey (`Independent Researcher`) — [jacob.michael.bailey@gmail.com](mailto:jacob.michael.bailey@gmail.com) | ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)

## Key Findings

1. **Neomorphic Non-Addiction vs. Lineage Survival Splits (Broad DepMap `N = 1,208` & 4 GEO Cohorts `N = 80`):** Acute *IDH1* CRISPR dependency is `0.0%` across CNS/diffuse glioma (`0/71`), AML (`0/32`), and biliary/CCA (`0/35`) (`gnomAD LoF o/e = 0.716`), while `BCL2` is AML-restricted (`28.1%` vs. `0.0%` glioma/CCA) and solid tumors depend on `BCL2L1` (`80.3%`/`91.4%`), `GPX4` (`81.7%` glioma), `DNMT1` (`73.2%`/`68.6%`), and `MCL1` (`67.6%`/`51.4%`). Human RNA-seq refutes CellGemma's mitotic hallucination (`+AURKA/+CENPA/+CDC20` → all strongly suppressed), validates `GFAP`/`SOX10` glial maturation and `cGAS–STING–ISG15–CXCL10` innate tumor immunity, and exposes compensatory solid-tumor `MCL1`/`BCL2L1` survival surges.
2. **Glioma/AML/CCA-Stratified OpenFDA FAERS & Real-World DDIs:** Strictly inside glioma (`N = 32,272`), vorasidenib (`N = 491`) dominates Broad DILI (`34.22%`, `ROR 12.31`, `OR = 31.99` vs. glioma ivosidenib, `OR = 11.58` vs. temozolomide) and Severe Liver Injury (`16.70%`, `ROR 9.50`) with `0.0%` mortality (`0/220`) but a median start-to-stop/receipt duration of `88.0 d` (`n = 131/220`)—peaking after month-2 LFT step-down—while refuting global seizure confounding (`ROR 8.24 → 1.39`, `p = 0.434` vs. ivosidenib). Inside AML (`N = 144,002`) and CCA (`N = 9,546`), ivosidenib drives QTc/TdP (`ROR 5.31`/`15.50`, amplified `OR = 5.25`, `p = 3.35e-08` by QTc co-drugs and `OR = 4.76` by azole CYP3A4 inhibitors, median duration `113.0 d`) and `31.0%` fatal Differentiation Syndrome (median `26.0 d`).
3. **Homodimer-Interface Entombment Trap & Open Intrasubunit PROTAC Portals:** Partner-chain ablation across nine `2.05–3.00 Å` biological homodimers shows vorasidenib (`6VEI`/`6ADG`) is entombed at `0.7–0.9%` total SASA (`C13` `0.0%` intact dimer vs. `89.4%`/`80.9%` monomer mirage), whereas olutasidenib (`6U4J` `C3` `26.2%`, `25` dual-subunit lysines), ivosidenib (`8T7O` `C18` `96.3%`, `23` lysines), `S280F`-active safusidenib (`7PJN` `C21` `30.0%`), and July 2026 covalent `Cys269` LY3410738 (`36UJ` `C18` `87.2%`) offer unobstructed exits. Programmatically CCD-verified `IDH1-PROTAC-3` (`Oluta-CRBN`, `MW 737.22 Da`, `cLogP 2.97`, `TPSA 180.7 Å²`, `HBD 3`, `BasN 0`) leads compactness while quantifying passive-BBB hurdles.

## Repository Contents

| File | Description |
|---|---|
| `IDH1_Verified_AI_Target_Triage_Preprint.md` / `.pdf` | Full typeset preprint manuscript & 300-DPI PDF |
| `depmap_idh1_analysis.py` → `depmap_idh1_codependencies.csv` | Broad DepMap 3-lineage CRISPR essentiality & correlation audit |
| `geo_idh1_audit.py` → `geo_idh1_audit_results.csv` | 4-cohort human *IDH1*-mutant bulk RNA-seq audit (`N = 80`) |
| `faers_idh1_analysis.py` → `faers_idh1_results.csv` | Global + Glioma/AML/CCA FAERS disproportionality, Fisher DDIs, case severity & 2025–2026 label audit |
| `pdb_idh1_structure_sasa.py` → `idh1_pdb_sasa_summary.csv`, `idh1_pdb_lysines.csv` | 9-crystal `2.05–3.00 Å` biological homodimer contact, partner ablation & 160-pt Shrake–Rupley SASA audit |
| `validate_idh1_protacs_rdkit.py` → `idh1_protac_candidates.csv`, `figures/Figure4_IDH1_PROTAC_2D_Structures.png` | RDKit validation, programmatic CCD exit-atom assertions & 2D structures |
| `make_idh1_figures.py` → `figures/Figure1..3.png` | 300-DPI publication figures dynamically loaded exclusively from tracked CSVs |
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

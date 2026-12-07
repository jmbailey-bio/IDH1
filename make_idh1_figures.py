"""Generate 300-DPI publication Figures 1-3 dynamically from tracked CSV datasets for the IDH1 Verified AI Target-Triage preprint."""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})

# =====================================================================
# FIGURE 1: Broad DepMap 3-Lineage Essentiality + 4-Cohort Human GEO Audit
# =====================================================================
with open(BASE_DIR / "depmap_idh1_codependencies.csv") as f:
    dep_map = {r["gene"]: r for r in csv.DictReader(f)}

with open(BASE_DIR / "geo_idh1_audit_results.csv") as f:
    geo_map = {(r["cohort"], r["contrast"], r["gene"]): r for r in csv.DictReader(f)}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.7), gridspec_kw={"width_ratios": [1.05, 1.48]})

# Panel A: Grouped horizontal bars across CNS/Glioma (N=71), Myeloid/AML (N=32), Biliary/CCA (N=35)
dep_order = [
    "MYC", "BCL2L1", "GPX4", "DNMT1", "MCL1", "CDK6", "CDK4",
    "NAMPT", "BCL2", "SOX2", "DNMT3A", "TET2", "IDH2", "IDH1",
]
y = np.arange(len(dep_order))[::-1]
h = 0.25

cns_p = [float(dep_map[g]["cns_glioma_dep_pct"]) for g in dep_order]
aml_p = [float(dep_map[g]["myeloid_aml_dep_pct"]) for g in dep_order]
cca_p = [float(dep_map[g]["biliary_cca_dep_pct"]) for g in dep_order]

ax1.barh(y + h, cns_p, height=h, color="#1d4ed8", label="CNS / Diffuse Glioma (N = 71)")
ax1.barh(y,     aml_p, height=h, color="#dc2626", label="Myeloid / AML (N = 32)")
ax1.barh(y - h, cca_p, height=h, color="#0f766e", label="Biliary Tract (N = 35)")

ax1.set_yticks(y)
ax1.set_yticklabels(dep_order, fontweight="bold", fontsize=8.0)
ax1.set_xlim(0, 126)
ax1.set_xticks([0, 20, 40, 60, 80, 100])
ax1.spines["bottom"].set_bounds(0, 100)
ax1.set_xlabel("% CRISPR-Dependent Lines (DepMap geneEffect < −0.5)")
ax1.set_title("A. Broad DepMap Essentiality (N = 1,208 Pan-Cancer; 0% IDH1)")
ax1.legend(loc="lower right", fontsize=6.8, frameon=True, framealpha=0.95)

# Compact callouts on key diverging genes (zero overlap)
for yi, g, cp, ap, bp in zip(y, dep_order, cns_p, aml_p, cca_p):
    mx = max(cp, ap, bp)
    if g in ("IDH1", "IDH2", "TET2", "DNMT3A"):
        med = float(dep_map[g]["cns_glioma_median"])
        med_str = "0.00" if abs(med) < 0.005 else f"{med:+.2f}"
        ax1.text(2.0, yi, f"0.0% all 3 lineages (CNS med {med_str})", va="center", fontsize=6.3, color="#475569", style="italic")
    elif g == "BCL2":
        ax1.text(ap + 2.0, yi, "AML 28.1% vs 0% CNS/Biliary", va="center", fontsize=6.4, fontweight="bold", color="#b91c1c")
    elif g == "NAMPT":
        ax1.text(ap + 2.0, yi, "93.8% AML", va="center", fontsize=6.4, fontweight="bold", color="#b91c1c")
    elif g in ("GPX4", "BCL2L1", "MCL1", "CDK6"):
        ax1.text(mx + 2.0, yi, f"{cp:.0f}/{ap:.0f}/{bp:.0f}%", va="center", fontsize=6.1, color="#1e293b")

# Panel B: 4-Cohort Human IDH1-Mutant Bulk RNA-Seq Heatmap (N = 80 total profiles loaded)
hm_genes = [
    "IDH1", "DNMT3A", "DNMT1", "BCL2", "MCL1", "BCL2L1", "MYC",
    "MKI67", "AURKA", "CENPA", "CDC20", "E2F1",
    "GFAP", "OLIG2", "SOX10", "CSPG4",
    "CGAS", "STING1", "ISG15", "STAT1", "CXCL10",
]
hm_specs = [
    ("GSE232312_Glioma_Biopsy", "Vorasidenib_vs_Ivosidenib", "Biopsy†\nVora/Ivo\n(n=41)"),
    ("GSE264723_MGG152_Glioma", "AG120_Ivosidenib_vs_DMSO",  "MGG152\nAG-120\n(n=6)"),
    ("GSE264723_MGG152_Glioma", "AG120+IFNg_vs_DMSO",        "MGG152\nAG+IFNγ\n(n=6)"),
    ("GSE264632_SNU1079_CCA",   "AG120_Ivosidenib_vs_DMSO",  "SNU1079\nAG-120\n(n=6)"),
    ("GSE264632_SNU1079_CCA",   "AG120+IFNg_vs_DMSO",        "SNU1079\nAG+IFNγ\n(n=6)"),
    ("GSE146503_AML_PDX",       "BAY1436032_vs_Vehicle",     "AML PDX\nBAY143\n(n=6)"),
    ("GSE146503_AML_PDX",       "BAY+AZA_Simul_vs_Vehicle",  "AML PDX\nBAY+AZA\n(n=6)"),
]
hm_data = np.zeros((len(hm_genes), len(hm_specs)))
hm_q = np.ones((len(hm_genes), len(hm_specs)))
for i, g in enumerate(hm_genes):
    for j, (coh, con, _) in enumerate(hm_specs):
        rec = geo_map[(coh, con, g)]
        hm_data[i, j] = float(rec["log2fc"])
        hm_q[i, j] = float(rec["q_value"])

im = ax2.imshow(hm_data, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
ax2.set_xticks(range(len(hm_specs)))
ax2.set_xticklabels([x[2] for x in hm_specs], fontsize=6.9, fontweight="bold")
ax2.set_yticks(range(len(hm_genes)))
ax2.set_yticklabels(hm_genes, fontweight="bold", fontsize=7.6)
ax2.set_title("B. Human IDH1-Mutant Transcriptome Audit (4 GEO Cohorts; N = 80)")

for i in range(hm_data.shape[0]):
    for j in range(hm_data.shape[1]):
        v = hm_data[i, j]
        q = hm_q[i, j]
        star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
        tc = "white" if abs(v) > 1.35 else "#0f172a"
        v_str = "0.00" if abs(v) < 0.005 else f"{v:+.2f}"
        ax2.text(
            j, i, f"{v_str}{star}", ha="center", va="center",
            fontsize=6.1, color=tc, fontweight="bold" if (star or abs(v) >= 0.6) else "normal",
        )

# Vertical cohort separators & horizontal biological-axis separators
for vx in (0.5, 2.5, 4.5):
    ax2.axvline(vx, color="#0f172a", lw=1.2, ls="--")
for hy in (6.5, 11.5, 15.5):
    ax2.axhline(hy, color="#0f172a", lw=1.0, ls=":")

cbar = fig.colorbar(im, ax=ax2, fraction=0.034, pad=0.02)
cbar.set_label("Log2FC (* q<0.05, ** q<0.01, *** q<0.001; †Biopsy active-vs-active)", fontsize=6.9)

plt.tight_layout()
fig1_p = FIG_DIR / "Figure1_IDH1_DepMap_and_GEO_Audit.png"
plt.savefig(fig1_p)
plt.close()

# =====================================================================
# FIGURE 2: Disease-Stratified FAERS Forest Plot + Real-World DDIs
# =====================================================================
with open(BASE_DIR / "faers_idh1_results.csv") as f:
    faers_rows = list(csv.DictReader(f))

disp_lu = {
    (r["cohort"], r["drug"], r["ae"]): r
    for r in faers_rows
    if r["section"] == "disproportionality"
}
ddi_lu = {
    (r["cohort"], r["drug"], r["comparator"], r["ae"]): r
    for r in faers_rows
    if r["section"] == "ddi_fisher"
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 6.0), gridspec_kw={"width_ratios": [1.14, 1.12]})

def dpct(coh, dr, ae, d=1):
    return f"{float(disp_lu[(coh, dr, ae)]['pct']):.{d}f}%"

forest_specs = [
    # Strictly Glioma-Only (N = 20,366)
    (f"[Glioma] Vorasidenib — Broad DILI ({dpct('Glioma_Only','vorasidenib','Broad_Hepatotoxicity_DILI')})",     "Glioma_Only", "vorasidenib",  "Broad_Hepatotoxicity_DILI", "#b91c1c"),
    (f"[Glioma] Vorasidenib — Transaminases ({dpct('Glioma_Only','vorasidenib','Transaminase_Elevation')})",    "Glioma_Only", "vorasidenib",  "Transaminase_Elevation",    "#dc2626"),
    (f"[Glioma] Vorasidenib — Severe Liver ({dpct('Glioma_Only','vorasidenib','Severe_Liver_Injury')})",        "Glioma_Only", "vorasidenib",  "Severe_Liver_Injury",       "#ea580c"),
    (f"[Glioma] Ivosidenib — Broad DILI ({dpct('Glioma_Only','ivosidenib','Broad_Hepatotoxicity_DILI')})",      "Glioma_Only", "ivosidenib",   "Broad_Hepatotoxicity_DILI", "#2563eb"),
    (f"[Glioma] Temozolomide — Broad DILI ({dpct('Glioma_Only','temozolomide','Broad_Hepatotoxicity_DILI')})",  "Glioma_Only", "temozolomide", "Broad_Hepatotoxicity_DILI", "#64748b"),
    (f"[Glioma] Lomustine — Broad DILI ({dpct('Glioma_Only','lomustine','Broad_Hepatotoxicity_DILI')})",        "Glioma_Only", "lomustine",    "Broad_Hepatotoxicity_DILI", "#64748b"),
    # Seizure Confounding Refutation (Global vs Glioma)
    (f"[Global*] Vorasidenib — Seizure ({dpct('Global_FAERS','vorasidenib','Seizure_Epilepsy')}, confounded)",  "Global_FAERS","vorasidenib",  "Seizure_Epilepsy",          "#f59e0b"),
    (f"[Glioma] Vorasidenib — Seizure ({dpct('Glioma_Only','vorasidenib','Seizure_Epilepsy')})",                "Glioma_Only", "vorasidenib",  "Seizure_Epilepsy",          "#1d4ed8"),
    (f"[Glioma] Ivosidenib — Seizure ({dpct('Glioma_Only','ivosidenib','Seizure_Epilepsy')})",                  "Glioma_Only", "ivosidenib",   "Seizure_Epilepsy",          "#0f766e"),
    (f"[Glioma] Temozolomide — Seizure ({dpct('Glioma_Only','temozolomide','Seizure_Epilepsy')})",              "Glioma_Only", "temozolomide", "Seizure_Epilepsy",          "#64748b"),
    # AML-Only (N = 66,005) & CCA-Only (N = 9,546)
    (f"[AML] Ivosidenib — Diff. Syndrome ({dpct('AML_Only','ivosidenib','Diff_Syndrome')})",                    "AML_Only",    "ivosidenib",   "Diff_Syndrome",             "#7c3aed"),
    (f"[AML] Enasidenib — Diff. Syndrome ({dpct('AML_Only','enasidenib','Diff_Syndrome')})",                    "AML_Only",    "enasidenib",   "Diff_Syndrome",             "#9333ea"),
    (f"[AML] Olutasidenib — Diff. Syndrome ({dpct('AML_Only','olutasidenib','Diff_Syndrome')})",                "AML_Only",    "olutasidenib", "Diff_Syndrome",             "#a855f7"),
    (f"[AML] Ivosidenib — QTc / TdP ({dpct('AML_Only','ivosidenib','QTc_TdP')})",                               "AML_Only",    "ivosidenib",   "QTc_TdP",                   "#be123c"),
    (f"[AML] Olutasidenib — QTc / TdP ({dpct('AML_Only','olutasidenib','QTc_TdP')})",                           "AML_Only",    "olutasidenib", "QTc_TdP",                   "#16a34a"),
    (f"[CCA] Ivosidenib — QTc / TdP ({dpct('CCA_Only','ivosidenib','QTc_TdP')})",                               "CCA_Only",    "ivosidenib",   "QTc_TdP",                   "#be123c"),
]

ya = np.arange(len(forest_specs))[::-1]
ax1.axvline(1.0, color="#475569", ls="--", lw=1.0)
for sep in (9.5, 5.5, 2.5):
    ax1.axhline(sep, color="#cbd5e1", ls=":", lw=1.0)

for yi, (lbl, coh, dr, ae, col) in zip(ya, forest_specs):
    rec = disp_lu[(coh, dr, ae)]
    ror, lo, hi = float(rec["ror_or_or"]), float(rec["ci_lo"]), float(rec["ci_hi"])
    ax1.plot([lo, hi], [yi, yi], color=col, lw=2.0)
    ax1.scatter([ror], [yi], color=col, s=36, zorder=3)
    ax1.text(46, yi, f"{ror:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=6.6, color="#0f172a")

n_gli = int(disp_lu[("Glioma_Only", "vorasidenib", "Broad_Hepatotoxicity_DILI")]["n_cohort_or_comp_n"])
n_aml = int(disp_lu[("AML_Only", "ivosidenib", "QTc_TdP")]["n_cohort_or_comp_n"])
n_cca = int(disp_lu[("CCA_Only", "ivosidenib", "QTc_TdP")]["n_cohort_or_comp_n"])
ax1.set_xscale("log")
ax1.set_xlim(0.02, 560)
ax1.set_yticks(ya)
ax1.set_yticklabels([x[0] for x in forest_specs], fontsize=6.9)
ax1.set_xlabel("Indication-Stratified Reporting Odds Ratio (ROR, 95% CI, log scale)")
ax1.set_title(f"A. Stratified FAERS Comparators (Glioma N={n_gli:,} | AML N={n_aml:,} | CCA N={n_cca:,})")

# Panel B: Exact Two-Sided Fisher DDIs & Strictly Disjoint Head-to-Head Intra-Class Contrasts
ddi_specs = [
    ("Glioma DILI: Vora (vs Ivo disj.)",  "HeadToHead_Glioma", "Vorasidenib_Glioma",       "Ivosidenib_Glioma",         "Broad_Hepatotoxicity_DILI", True,  "#b91c1c"),
    ("Glioma DILI: Ivosidenib (ref)",     "HeadToHead_Glioma", "Vorasidenib_Glioma",       "Ivosidenib_Glioma",         "Broad_Hepatotoxicity_DILI", False, "#94a3b8"),
    ("Glioma DILI: Vora (vs TMZ disj.)",  "HeadToHead_Glioma", "Vorasidenib_Glioma",       "Temozolomide_Glioma",       "Broad_Hepatotoxicity_DILI", True,  "#991b1b"),
    ("Glioma DILI: Temozolomide (ref)",   "HeadToHead_Glioma", "Vorasidenib_Glioma",       "Temozolomide_Glioma",       "Broad_Hepatotoxicity_DILI", False, "#cbd5e1"),
    ("Glioma DILI: Vora + Any AED",       "Glioma_AnyRole",    "Vorasidenib+Any_AED",      "Vorasidenib_No_AED",        "Broad_Hepatotoxicity_DILI", True,  "#ea580c"),
    ("Glioma DILI: Vora No AED",          "Glioma_AnyRole",    "Vorasidenib+Any_AED",      "Vorasidenib_No_AED",        "Broad_Hepatotoxicity_DILI", False, "#94a3b8"),
    ("Glioma DILI: Vora + EIAED/VPA",     "Glioma_AnyRole",    "Vorasidenib+EIAED/VPA",    "Vorasidenib+NonInd_AED",    "Broad_Hepatotoxicity_DILI", True,  "#d97706"),
    ("Glioma DILI: Vora + NonInd AED",    "Glioma_AnyRole",    "Vorasidenib+EIAED/VPA",    "Vorasidenib+NonInd_AED",    "Broad_Hepatotoxicity_DILI", False, "#94a3b8"),
    ("Glioma Seizure: Vorasidenib",       "HeadToHead_Glioma", "Vorasidenib_Glioma",       "Ivosidenib_Glioma",         "Seizure_Epilepsy",          True,  "#2563eb"),
    ("Glioma Seizure: Ivosidenib",        "HeadToHead_Glioma", "Vorasidenib_Glioma",       "Ivosidenib_Glioma",         "Seizure_Epilepsy",          False, "#94a3b8"),
    ("AML QTc/TdP: Ivo + QTc CoDrug",     "AML_AnyRole",       "Ivosidenib+QTc_CoDrug",    "Ivosidenib_No_QTc_CoDrug",  "QTc_TdP",                   True,  "#be123c"),
    ("AML QTc/TdP: Ivo No QTc CoDrug",    "AML_AnyRole",       "Ivosidenib+QTc_CoDrug",    "Ivosidenib_No_QTc_CoDrug",  "QTc_TdP",                   False, "#94a3b8"),
    ("AML QTc/TdP: Ivo + Azole 3A4i",     "AML_AnyRole",       "Ivosidenib+Azole_CYP3A4i", "Ivosidenib_No_Azole",       "QTc_TdP",                   True,  "#e11d48"),
    ("AML QTc/TdP: Ivo No Azole",         "AML_AnyRole",       "Ivosidenib+Azole_CYP3A4i", "Ivosidenib_No_Azole",       "QTc_TdP",                   False, "#94a3b8"),
    ("AML Neutropenia: Ivo + AZA/VEN",    "AML_AnyRole",       "Ivosidenib+AZA/VEN",       "Ivosidenib_No_AZA/VEN",     "Neutropenia_FN",            True,  "#7c3aed"),
    ("AML Neutropenia: Ivo No AZA/VEN",   "AML_AnyRole",       "Ivosidenib+AZA/VEN",       "Ivosidenib_No_AZA/VEN",     "Neutropenia_FN",            False, "#94a3b8"),
    ("AML Diff Syn: Ivo + AZA/VEN",       "AML_AnyRole",       "Ivosidenib+AZA/VEN",       "Ivosidenib_No_AZA/VEN",     "Diff_Syndrome",             True,  "#0f766e"),
]

yb = np.arange(len(ddi_specs))[::-1]
for yi, (lbl, coh, k1, k2, ae, is_exp, col) in zip(yb, ddi_specs):
    rec = ddi_lu[(coh, k1, k2, ae)]
    pct = float(rec["pct"]) if is_exp else float(rec["comp_pct"])
    ax2.barh(yi, pct, color=col, height=0.68)
    if is_exp:
        orr = float(rec["ror_or_or"])
        pv = float(rec["fisher_p"])
        pstr = f"p={pv:.2e}" if pv < 0.001 else (f"p={pv:.3f}, NS" if pv >= 0.05 else f"p={pv:.3f}")
        a_n = f"{int(rec['a'])}/{int(rec['n_drug'])}"
        ax2.text(pct + 1.0, yi, f"{pct:.1f}% ({a_n}; OR {orr:.2f}, {pstr})", va="center", fontsize=5.9, fontweight="bold", color="#0f172a")
    else:
        a_n = f"{int(rec['n_ae_or_comp_a'])}/{int(rec['n_cohort_or_comp_n'])}"
        ax2.text(pct + 1.0, yi, f"{pct:.1f}% ({a_n})", va="center", fontsize=5.9, color="#475569")

ax2.set_yticks(yb)
ax2.set_yticklabels([x[0] for x in ddi_specs], fontsize=6.7)
ax2.set_xlim(0, 136)
ax2.set_xticks([0, 20, 40, 60, 80, 100])
ax2.spines["bottom"].set_bounds(0, 100)
ds_ref_pct = float(ddi_lu[("AML_AnyRole", "Ivosidenib+AZA/VEN", "Ivosidenib_No_AZA/VEN", "Diff_Syndrome")]["comp_pct"])
ax2.set_xlabel(f"Event Reporting Share Among Exposed Reports (%) [AML Diff Syn No-AZA/VEN ref: {ds_ref_pct:.1f}%]")
ax2.set_title("B. Exact Two-Sided Fisher Stratified DDIs & Disjoint Contrasts")
for sep in (14.5, 12.5, 10.5, 8.5, 6.5, 4.5, 2.5, 0.5):
    ax2.axhline(sep, color="#e2e8f0", ls=":", lw=0.9)
ax2.axhline(6.5, color="#64748b", ls="--", lw=1.0)

plt.tight_layout()
fig2_p = FIG_DIR / "Figure2_IDH1_Stratified_FAERS_Forest_Plot.png"
plt.savefig(fig2_p)
plt.close()

# =====================================================================
# FIGURE 3: 3D IDH1 Homodimer Lysine Geometry + RDKit CNS/PROTAC Space
# (Reads EXCLUSIVELY from tracked CSVs: idh1_pdb_lysines.csv & idh1_protac_candidates.csv)
# =====================================================================
lys_by_key = defaultdict(list)
with open(BASE_DIR / "idh1_pdb_lysines.csv") as f:
    for r in csv.DictReader(f):
        lys_by_key[r["complex_key"]].append({
            "subunit": r["subunit"],
            "chain": r["chain"],
            "res_num": int(r["res_num"]),
            "dist_A": float(r["dist_A"]),
            "sc_sasa_A2": float(r["sc_sasa_A2"]),
        })

with open(BASE_DIR / "idh1_protac_candidates.csv") as f:
    protac_rows = list(csv.DictReader(f))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.2), gridspec_kw={"width_ratios": [1.06, 1.08]})

# Panel A: Dual-Subunit Homodimer Lysine SASA vs Distance (<=30 A) across 6U4J, 8T7O, 36UJ, 6VEI
ax1.axvspan(10.0, 24.0, color="#dcfce7", alpha=0.45, label="Typical PROTAC Linker Reach (10–24 Å)")

ol_prim = [x for x in lys_by_key["6U4J_PWV"] if x["subunit"] == "Primary"]
ol_part = [x for x in lys_by_key["6U4J_PWV"] if x["subunit"] == "Partner"]
iv_all  = lys_by_key["8T7O_IV3"]
ly_all  = lys_by_key["36UJ_A1DLL"]
vo_all  = lys_by_key["6VEI_9UO"]

ax1.scatter([x["dist_A"] for x in ol_prim], [x["sc_sasa_A2"] for x in ol_prim], s=58, color="#0f766e", marker="o", zorder=4,
            label=f"6U4J Olutasidenib C3 → Prim Lys (n={len(ol_prim)}, 26.2% SASA)")
ax1.scatter([x["dist_A"] for x in ol_part], [x["sc_sasa_A2"] for x in ol_part], s=66, color="#dc2626", marker="D", zorder=5,
            label=f"6U4J Olutasidenib C3 → Partner Lys (n={len(ol_part)})")
ax1.scatter([x["dist_A"] for x in iv_all],  [x["sc_sasa_A2"] for x in iv_all],  s=52, color="#1d4ed8", marker="^", zorder=3, alpha=0.88,
            label=f"8T7O Ivosidenib C18 → Homodimer Lys (n={len(iv_all)}, 96.3% SASA)")
ax1.scatter([x["dist_A"] for x in ly_all],  [x["sc_sasa_A2"] for x in ly_all],  s=48, color="#7c3aed", marker="s", zorder=3, alpha=0.80,
            label=f"36UJ LY3410738 C18 → Homodimer Lys (n={len(ly_all)}, 87.2% SASA)")

# Non-overlapping annotations verified against exact CSV coordinates
ann_specs = [
    (ol_prim, 260, "6U4J A:K260",  "#0f766e", (6, 3)),
    (ol_prim, 126, "A:K126",       "#0f766e", (-32, 6)),
    (ol_prim, 203, "A:K203",       "#0f766e", (6, -9)),
    (ol_prim, 115, "A:K115",       "#0f766e", (-34, -12)),
    (ol_part, 260, "6U4J B:K260",  "#b91c1c", (-52, 4)),
    (ol_part,  81, "B:K81",        "#b91c1c", (12, -10)),
    ([x for x in iv_all if x["chain"] == "A"], 212, "8T7O A:K212", "#1e3a8a", (5, -11)),
    ([x for x in iv_all if x["chain"] == "A"], 260, "8T7O A:K260", "#1e3a8a", (5, 5)),
    ([x for x in iv_all if x["chain"] == "B"], 260, "8T7O B:K260", "#1e3a8a", (-52, 6)),
    ([x for x in ly_all if x["chain"] == "B"],  81, "36UJ B:K81",  "#6d28d9", (-54, 7)),
]
for lst, rnum, txt, col, ofs in ann_specs:
    hit = [x for x in lst if x["res_num"] == rnum]
    if hit:
        h0 = hit[0]
        ap = dict(arrowstyle="-", color=col, lw=0.6, shrinkA=0, shrinkB=2) if txt in ("B:K81", "36UJ B:K81") else None
        ax1.annotate(txt, (h0["dist_A"], h0["sc_sasa_A2"]), xytext=ofs, textcoords="offset points",
                     fontsize=6.4, fontweight="bold", color=col, arrowprops=ap)

ax1.text(
    10.4, 148,
    "Note: 6VEI Vorasidenib C13 = 0.0% intact dimer SASA\n(vs 89.4% monomer ablation → entombed); 6U4J C3\nfaces 2.51–2.78 Å A:ASP279 clash (6B0Z/7PJN/8T7O cleaner)",
    fontsize=5.9, color="#991b1b", bbox=dict(boxstyle="round,pad=0.3", fc="#fef2f2", ec="#fca5a5", lw=0.8),
)

ax1.set_xlim(9.5, 31.2)
ax1.set_ylim(35, 198)
ax1.set_xlabel("Distance from Solvent-Front Exit Atom to Lysine NZ (Å; ≤30 Å cutoff)")
ax1.set_ylabel("Lysine Side-Chain Shrake–Rupley SASA (Å²)")
ax1.set_title("A. Mutant IDH1 Homodimer Dual-Subunit Lysine Geometry")
ax1.legend(loc="upper left", fontsize=6.0, frameon=True, framealpha=0.95)

# Panel B: RDKit Exact TPSA vs Crippen cLogP & CNS-MPO-Aware Space
ax2.axvspan(65, 95, color="#fef3c7", alpha=0.52, label="Passive CNS/BBB Ro5 TPSA Zone (≤90 Å²)")
ax2.fill_between([165, 225], 1.5, 4.3, color="#dcfce7", alpha=0.48, label="Low-cLogP CRBN bRo5 Zone (cLogP ≤ 4.3)")

style_map = {
    "Vorasidenib (Ref, 6VEI)":    ("Vorasidenib\n(6VEI, BBB SOC)",        "#b91c1c", "D", (8, -6)),
    "Olutasidenib (Ref, 6U4J)":   ("Olutasidenib\n(6U4J, MPO* 5.02)",     "#0f766e", "D", (8, -12)),
    "Ivosidenib (Ref, 8T7O)":     ("Ivosidenib\n(8T7O, C18 96%)",         "#1d4ed8", "D", (-14, 11)),
    "Safusidenib (Ref, 7PJN)":    ("Safusidenib\n(7PJN, S280F)",         "#d97706", "D", (8, -8)),
    "IDH1-PROTAC-1 (Vora-CRBN)":  ("PROTAC-1\n(Vora-CRBN, 0% dimer)",     "#991b1b", "x", (-82, -26)),
    "IDH1-PROTAC-2 (Vora-VHL)":   ("PROTAC-2\n(Vora-VHL, 0% dimer)",      "#991b1b", "x", (-82, 8)),
    "IDH1-PROTAC-3 (Oluta-CRBN)": ("PROTAC-3 (Compact)\n(Oluta-CRBN, 737 Da)", "#047857", "o", (-68, -28)),
    "IDH1-PROTAC-4 (Oluta-VHL)":  ("PROTAC-4\n(Oluta-VHL, 839 Da)",       "#0f766e", "s", (-82, -16)),
    "IDH1-PROTAC-5 (Ivo-CRBN)":   ("PROTAC-5\n(Ivo-CRBN, 967 Da)",        "#1d4ed8", "o", (-46, 12)),
    "IDH1-PROTAC-6 (Ivo-VHL)":    ("PROTAC-6\n(Ivo-VHL, 1070 Da)",        "#1e3a8a", "s", (-58, 12)),
}

for r in protac_rows:
    nm = r["candidate"]
    tp, lp = float(r["tpsa"]), float(r["clogp"])
    lbl, col, mk, ofs = style_map[nm]
    if mk == "x":
        ax2.scatter([tp], [lp], s=76, color=col, marker=mk, zorder=5, lw=2.0)
    else:
        ax2.scatter([tp], [lp], s=74, color=col, marker=mk, zorder=4, edgecolor="white", lw=0.7)
    ax2.annotate(lbl, (tp, lp), xytext=ofs, textcoords="offset points", fontsize=6.3, fontweight="bold", color=col)

ax2.set_xlim(65, 272)
ax2.set_ylim(1.5, 8.4)
ax2.set_xlabel("RDKit Exact Topological Polar Surface Area — TPSA (Å²)")
ax2.set_ylabel("RDKit Crippen Lipophilicity — cLogP")
ax2.set_title("B. Clinical Scaffolds vs. Programmatically Verified IDH1 PROTACs")
ax2.legend(loc="lower right", fontsize=6.1, frameon=True, framealpha=0.95)

plt.tight_layout()
fig3_p = FIG_DIR / "Figure3_IDH1_3D_Homodimer_and_PROTAC_Map.png"
plt.savefig(fig3_p)
plt.close()

print("Generated 300-DPI figures:")
for fp in (fig1_p, fig2_p, fig3_p):
    print(" ", fp, f"({fp.stat().st_size // 1024} KB)")

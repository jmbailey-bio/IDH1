"""Reproducible four-cohort human IDH1-mutant glioma, cholangiocarcinoma, and AML RNA-seq audit (GSE232312, GSE264723, GSE264632, GSE146503)."""

import csv
import gzip
import math
import ssl
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE232312_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232312/suppl/GSE232312_gene_count_matrix.tsv.gz",
    "GSE264723_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264723/suppl/GSE264723_MGG152_PCG_RawCounts.csv.gz",
    "GSE264632_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264632/suppl/GSE264632_SNU1079_PCG_RawCounts.csv.gz",
    "GSE146503_tar":    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146503/suppl/GSE146503_RAW.tar",
}

# Pre-specified 36-gene panel spanning CellGemma predictions, epigenetic/metabolic regulators,
# astroglial/oligodendroglial/myeloid differentiation, cell cycle, survival, and cGAS-STING dsDNA immunity.
MARKERS = [
    # CellGemma 5/5 core DOWN claims & IDH/epigenetic axis
    ("IDH1",    "IDH_epigenetic"),
    ("IDH2",    "IDH_epigenetic"),
    ("DNMT3A",  "IDH_epigenetic"),
    ("DNMT1",   "IDH_epigenetic"),
    ("TET2",    "IDH_epigenetic"),
    ("GOT2",    "IDH_epigenetic"),
    # CellGemma survival / oncogenic DOWN claims + solid-tumor collateral survival
    ("BCL2",    "Survival_oncogenic"),
    ("MCL1",    "Survival_oncogenic"),
    ("BCL2L1",  "Survival_oncogenic"),
    ("MYC",     "Survival_oncogenic"),
    ("GPX4",    "Survival_oncogenic"),
    ("HIF1A",   "Survival_oncogenic"),
    ("VEGFA",   "Survival_oncogenic"),
    # CellGemma mitotic hallucination checks (+AURKA/+CENPA/+CDC20) & proliferation
    ("MKI67",   "Cell_cycle_mitosis"),
    ("AURKA",   "Cell_cycle_mitosis"),
    ("CENPA",   "Cell_cycle_mitosis"),
    ("CDC20",   "Cell_cycle_mitosis"),
    ("E2F1",    "Cell_cycle_mitosis"),
    ("WEE1",    "Cell_cycle_mitosis"),
    # Astroglial differentiation (CellGemma +GFAP check) & glioma stemness
    ("GFAP",    "Glial_diff_stemness"),
    ("AQP4",    "Glial_diff_stemness"),
    ("ALDH1L1", "Glial_diff_stemness"),
    ("S100B",   "Glial_diff_stemness"),
    ("OLIG2",   "Glial_diff_stemness"),
    ("SOX2",    "Glial_diff_stemness"),
    ("SOX10",   "Glial_diff_stemness"),
    ("CSPG4",   "Glial_diff_stemness"),
    # Myeloid differentiation (AML)
    ("ITGAM",   "Myeloid_diff"),
    ("CD14",    "Myeloid_diff"),
    ("LYZ",     "Myeloid_diff"),
    # cGAS-STING dsDNA sensing & innate tumor immunity (Wu et al. Science 2024; Mellinghoff Nat Med 2023)
    ("CGAS",    "Innate_immunity_ISG"),
    ("STING1",  "Innate_immunity_ISG"),
    ("ISG15",   "Innate_immunity_ISG"),
    ("STAT1",   "Innate_immunity_ISG"),
    ("CXCL10",  "Innate_immunity_ISG"),
    ("IRF7",    "Innate_immunity_ISG"),
]

ALIASES = {
    "CGAS":   ["CGAS", "MB21D1", "C6orf150"],
    "STING1": ["STING1", "TMEM173", "MPYS"],
}


def fetch(key: str, filename: str) -> Path:
    p = CACHE_DIR / filename
    if not p.exists():
        req = urllib.request.Request(URLS[key], headers={"User-Agent": "jmbailey-bio-idh1/1.0"})
        with urllib.request.urlopen(req, timeout=120, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def bh_fdr(pvals):
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.array(pvals, dtype=float)[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        q[i] = val
        prev = val
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q, 0.0, 1.0)
    return out.tolist()


def normalize_cpm(df_counts: pd.DataFrame) -> pd.DataFrame:
    totals = df_counts.sum(axis=0).replace(0, np.nan)
    return df_counts.div(totals, axis=1) * 1e6


def resolve_gene(df: pd.DataFrame, sym: str):
    if sym in df.index:
        return sym
    for alt in ALIASES.get(sym, []):
        if alt in df.index:
            return alt
    return None


def run_contrast(expr_df: pd.DataFrame, unit: str, cohort: str, contrast: str, trt_cols: list, ctrl_cols: list):
    sub_rows = []
    pvals = []
    for sym, axis in MARKERS:
        key = resolve_gene(expr_df, sym)
        if key is None:
            continue
        t_vals = expr_df.loc[key, trt_cols].to_numpy(dtype=float)
        c_vals = expr_df.loc[key, ctrl_cols].to_numpy(dtype=float)
        m_t = float(np.mean(t_vals))
        m_c = float(np.mean(c_vals))
        l2fc = math.log2((m_t + 1.0) / (m_c + 1.0))

        lt = np.log2(t_vals + 1.0)
        lc = np.log2(c_vals + 1.0)
        if np.allclose(lt, lt[0]) and np.allclose(lc, lc[0]) and np.isclose(lt[0], lc[0]):
            wp = 1.0
        else:
            _, wp = ttest_ind(lt, lc, equal_var=False)
            wp = 1.0 if not math.isfinite(float(wp)) else float(wp)
        try:
            _, mp = mannwhitneyu(t_vals, c_vals, alternative="two-sided", method="exact")
        except Exception:
            _, mp = mannwhitneyu(t_vals, c_vals, alternative="two-sided")
        mp = float(mp)

        pvals.append(wp)
        sub_rows.append({
            "cohort": cohort,
            "contrast": contrast,
            "unit": unit,
            "n_trt": len(trt_cols),
            "n_ctrl": len(ctrl_cols),
            "gene": sym,
            "axis": axis,
            "ctrl_mean": round(m_c, 2),
            "trt_mean": round(m_t, 2),
            "log2fc": round(l2fc, 6),
            "welch_p": wp,
            "mwu_p": round(mp, 6),
        })
    qvals = bh_fdr(pvals)
    for row, q in zip(sub_rows, qvals):
        row["q_value"] = round(q, 6)
        row["welch_p"] = round(row["welch_p"], 6)
    return sub_rows


def load_gse232312():
    p = fetch("GSE232312_counts", "GSE232312_gene_count_matrix.tsv.gz")
    with gzip.open(p, "rt") as f:
        df = pd.read_csv(f, sep="\t")
    sample_cols = [c for c in df.columns if c.startswith("IVO_") or c.startswith("VORA_")]
    mat = df[["gene_id"] + sample_cols].dropna(subset=["gene_id"]).groupby("gene_id")[sample_cols].sum()
    return normalize_cpm(mat)


def load_gse264723():
    p = fetch("GSE264723_counts", "GSE264723_MGG152_PCG_RawCounts.csv.gz")
    with gzip.open(p, "rt") as f:
        df = pd.read_csv(f, index_col=0)
    df.index = df.index.astype(str)
    mat = df.groupby(df.index).sum()
    return normalize_cpm(mat)


def load_gse264632():
    p = fetch("GSE264632_counts", "GSE264632_SNU1079_PCG_RawCounts.csv.gz")
    with gzip.open(p, "rt") as f:
        df = pd.read_csv(f, index_col=0)
    df.index = df.index.astype(str)
    mat = df.groupby(df.index).sum()
    return normalize_cpm(mat)


def load_gse146503():
    p = fetch("GSE146503_tar", "GSE146503_RAW.tar")
    series_map = {}
    with tarfile.open(p, "r") as tf:
        for member in tf.getmembers():
            if not member.name.endswith(".txt.gz"):
                continue
            raw = gzip.decompress(tf.extractfile(member).read()).decode("utf-8", errors="replace")
            rows = {}
            for i, line in enumerate(raw.splitlines()):
                parts = line.split("\t")
                if len(parts) < 4:
                    continue
                if i == 0 and parts[3].upper() == "FPKM":
                    continue
                sym = parts[1].strip()
                try:
                    val = float(parts[3])
                except ValueError:
                    continue
                rows[sym] = rows.get(sym, 0.0) + val
            series_map[member.name] = pd.Series(rows)
    return pd.DataFrame(series_map).fillna(0.0)


def main():
    cpm232 = load_gse232312()
    cpm264g = load_gse264723()
    cpm264c = load_gse264632()
    fpkm146 = load_gse146503()

    print(f"Loaded GSE232312 (Glioma clinical biopsies): {cpm232.shape[1]} samples, {cpm232.shape[0]} genes")
    print(f"Loaded GSE264723 (MGG152 glioma R132H):      {cpm264g.shape[1]} samples, {cpm264g.shape[0]} genes")
    print(f"Loaded GSE264632 (SNU1079 CCA R132C):        {cpm264c.shape[1]} samples, {cpm264c.shape[0]} genes")
    print(f"Loaded GSE146503 (AML PDX R132C FPKM):       {fpkm146.shape[1]} samples, {fpkm146.shape[0]} genes")

    for name, df in [("GSE232312", cpm232), ("GSE264723", cpm264g), ("GSE264632", cpm264c), ("GSE146503", fpkm146)]:
        miss = [m for m, _ in MARKERS if resolve_gene(df, m) is None]
        print(f"  Missing markers in {name}: {miss}")

    all_rows = []

    # 1. GSE232312: Vorasidenib (n=20) vs Ivosidenib (n=21) in human perioperative IDH1-R132H glioma biopsies
    vora232 = [c for c in cpm232.columns if c.startswith("VORA_")]
    ivo232  = [c for c in cpm232.columns if c.startswith("IVO_")]
    all_rows.extend(run_contrast(cpm232, "CPM", "GSE232312_Glioma_Biopsy", "Vorasidenib_vs_Ivosidenib", vora232, ivo232))

    # 2. GSE264723: MGG152 human IDH1-R132H glioma neurospheres (5d 1 uM AG-120 +/- IFNg)
    v_g  = [f"MGG152_V{i}" for i in (1, 2, 3)]
    a_g  = [f"MGG152_A{i}" for i in (1, 2, 3)]
    i_g  = [f"MGG152_I{i}" for i in (1, 2, 3)]
    ai_g = [f"MGG152_AI{i}" for i in (1, 2, 3)]
    all_rows.extend(run_contrast(cpm264g, "CPM", "GSE264723_MGG152_Glioma", "AG120_Ivosidenib_vs_DMSO", a_g, v_g))
    all_rows.extend(run_contrast(cpm264g, "CPM", "GSE264723_MGG152_Glioma", "AG120+IFNg_vs_DMSO", ai_g, v_g))
    all_rows.extend(run_contrast(cpm264g, "CPM", "GSE264723_MGG152_Glioma", "AG120+IFNg_vs_IFNg", ai_g, i_g))

    # 3. GSE264632: SNU1079 human IDH1-R132C intrahepatic cholangiocarcinoma (5d 1 uM AG-120 +/- IFNg)
    v_c  = [f"SNU1079_V{i}_quant" for i in (1, 2, 3)]
    a_c  = [f"SNU1079_A{i}_quant" for i in (1, 2, 3)]
    i_c  = [f"SNU1079_I{i}_quant" for i in (1, 2, 3)]
    ai_c = [f"SNU1079_AI{i}_quant" for i in (1, 2, 3)]
    all_rows.extend(run_contrast(cpm264c, "CPM", "GSE264632_SNU1079_CCA", "AG120_Ivosidenib_vs_DMSO", a_c, v_c))
    all_rows.extend(run_contrast(cpm264c, "CPM", "GSE264632_SNU1079_CCA", "AG120+IFNg_vs_DMSO", ai_c, v_c))
    all_rows.extend(run_contrast(cpm264c, "CPM", "GSE264632_SNU1079_CCA", "AG120+IFNg_vs_IFNg", ai_c, i_c))

    # 4. GSE146503: Human IDH1-R132C AML CD45+ PDX cells (BAY1436032 +/- Azacitidine)
    ctrl_a = [c for c in fpkm146.columns if "Control" in c]
    bay_a  = [c for c in fpkm146.columns if "BAY1436032" in c]
    aza_a  = [c for c in fpkm146.columns if "Azacitidine" in c]
    seq_a  = [c for c in fpkm146.columns if "BAY_AZA_SEQ" in c]
    prl_a  = [c for c in fpkm146.columns if "PRL" in c]
    all_rows.extend(run_contrast(fpkm146, "FPKM", "GSE146503_AML_PDX", "BAY1436032_vs_Vehicle", bay_a, ctrl_a))
    all_rows.extend(run_contrast(fpkm146, "FPKM", "GSE146503_AML_PDX", "Azacitidine_vs_Vehicle", aza_a, ctrl_a))
    all_rows.extend(run_contrast(fpkm146, "FPKM", "GSE146503_AML_PDX", "BAY+AZA_Simul_vs_Vehicle", prl_a, ctrl_a))
    all_rows.extend(run_contrast(fpkm146, "FPKM", "GSE146503_AML_PDX", "BAY+AZA_Seq_vs_Vehicle", seq_a, ctrl_a))

    out_csv = BASE_DIR / "geo_idh1_audit_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {len(all_rows)} rows to {out_csv}\n")

    # Pretty print key cross-cohort summary table
    lu = {(r["cohort"], r["contrast"], r["gene"]): r for r in all_rows}
    cols = [
        ("GSE232312_Glioma_Biopsy", "Vorasidenib_vs_Ivosidenib", "Biop_Vo/Iv"),
        ("GSE264723_MGG152_Glioma", "AG120_Ivosidenib_vs_DMSO",  "MGG_AG120"),
        ("GSE264723_MGG152_Glioma", "AG120+IFNg_vs_DMSO",        "MGG_AG+IFN"),
        ("GSE264632_SNU1079_CCA",   "AG120_Ivosidenib_vs_DMSO",  "CCA_AG120"),
        ("GSE264632_SNU1079_CCA",   "AG120+IFNg_vs_DMSO",        "CCA_AG+IFN"),
        ("GSE146503_AML_PDX",       "BAY1436032_vs_Vehicle",     "AML_BAY"),
        ("GSE146503_AML_PDX",       "BAY+AZA_Simul_vs_Vehicle",  "AML_B+AZA"),
    ]
    hdr = f"{'Gene':9s} | " + " | ".join(f"{c[2]:11s}" for c in cols)
    print(hdr)
    print("-" * len(hdr))
    for sym, _ in MARKERS:
        vals = []
        for coh, con, _ in cols:
            r = lu.get((coh, con, sym))
            if r is None:
                vals.append(f"{'n/a':11s}")
            else:
                q = r["q_value"]
                st = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ""))
                vals.append(f"{r['log2fc']:+6.2f}{st:3s}  ")
        print(f"{sym:9s} | " + " | ".join(vals))


if __name__ == "__main__":
    main()

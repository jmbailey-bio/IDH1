"""Reproducible Broad DepMap CRISPR essentiality & multi-lineage co-dependency audit for IDH1 via Open Targets GraphQL v4."""

import csv
import json
import math
import ssl
import statistics
import urllib.request
from pathlib import Path

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Verified Ensembl IDs via Open Targets Platform GraphQL v4
GENES = {
    "IDH1":   "ENSG00000138413",
    "IDH2":   "ENSG00000182054",
    "TET2":   "ENSG00000168769",
    "DNMT3A": "ENSG00000119772",
    "DNMT1":  "ENSG00000130816",
    "BCL2":   "ENSG00000171791",
    "MCL1":   "ENSG00000143384",
    "BCL2L1": "ENSG00000171552",
    "MYC":    "ENSG00000136997",
    "OLIG2":  "ENSG00000205927",
    "SOX2":   "ENSG00000181449",
    "ATRX":   "ENSG00000085224",
    "TP53":   "ENSG00000141510",
    "CDKN2A": "ENSG00000147889",
    "CDK4":   "ENSG00000135446",
    "CDK6":   "ENSG00000105810",
    "NAMPT":  "ENSG00000105835",
    "GLS":    "ENSG00000115419",
    "GOT1":   "ENSG00000120053",
    "GOT2":   "ENSG00000125166",
    "GPX4":   "ENSG00000167468",
    "HIF1A":  "ENSG00000100644",
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""


def ot_query(sym: str, ensg: str):
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-idh1/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
        data = json.loads(r.read().decode())["data"]["target"]["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def main():
    gene_scores, cell_meta = {}, {}
    for sym, ensg in GENES.items():
        smap = {}
        for t in ot_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                smap[cid] = float(ge)
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or "",
                        tname,
                        sc.get("diseaseFromSource") or "",
                    )
        gene_scores[sym] = smap

    idh1 = gene_scores["IDH1"]
    all_lines = list(idh1.keys())
    idh1_dep = [c for c, v in idh1.items() if v < -0.5]

    cns_lines = [
        c for c in all_lines
        if any(k in cell_meta[c][1].lower() or k in cell_meta[c][2].lower()
               for k in ("cns", "brain", "glioma", "glioblastoma", "astrocytoma", "oligodendroglioma"))
    ]
    myeloid_lines = [
        c for c in all_lines
        if any(k in cell_meta[c][1].lower() or k in cell_meta[c][2].lower()
               for k in ("myeloid", "acute myeloid", "aml"))
    ]
    biliary_lines = [
        c for c in all_lines
        if any(k in cell_meta[c][1].lower() or k in cell_meta[c][2].lower()
               for k in ("biliary", "cholangiocarcinoma", "bile duct"))
    ]

    print(f"Total DepMap lines with IDH1 score: {len(all_lines)}")
    print(f"Pan-cancer IDH1-dependent (geneEffect < -0.5): {len(idh1_dep)} ({100.0*len(idh1_dep)/len(all_lines):.2f}%)")
    print(f"CNS/Brain/Glioma lines: {len(cns_lines)} (IDH1 < -0.5: {sum(idh1[c] < -0.5 for c in cns_lines)})")
    print(f"Myeloid/AML lines:      {len(myeloid_lines)} (IDH1 < -0.5: {sum(idh1[c] < -0.5 for c in myeloid_lines)})")
    print(f"Biliary/CCA lines:      {len(biliary_lines)} (IDH1 < -0.5: {sum(idh1[c] < -0.5 for c in biliary_lines)})")

    # Show distinct tissueNames and disease histologies for CNS, Myeloid, Biliary
    from collections import Counter
    print("\nTissues matched:")
    print("  CNS:", sorted({cell_meta[c][1] for c in cns_lines}), Counter(cell_meta[c][2] for c in cns_lines))
    print("  Myeloid:", sorted({cell_meta[c][1] for c in myeloid_lines}), Counter(cell_meta[c][2] for c in myeloid_lines))
    print("  Biliary:", sorted({cell_meta[c][1] for c in biliary_lines}), Counter(cell_meta[c][2] for c in biliary_lines))

    # Show most negative IDH1 lines pan-cancer & known IDH1-mutant cell lines if present
    print("\nTop 12 lowest IDH1 geneEffect lines pan-cancer:")
    for c in sorted(all_lines, key=lambda x: idh1[x])[:12]:
        nm, tis, dis = cell_meta[c]
        print(f"  {nm:16s} ({c}) | IDH1={idh1[c]:+.3f} | {tis} | {dis}")

    known_mut = {"HT1080", "RBE", "SNU1079", "JJ012", "BT142", "TS603", "MGG119", "CORL105", "HCCC9810", "TFK1", "SW1353"}
    print("\nKnown IDH1/IDH2-mutant reference cell lines in DepMap (if present):")
    for c in all_lines:
        nm_clean = cell_meta[c][0].upper().replace("-", "").replace("_", "")
        if nm_clean in known_mut:
            nm, tis, dis = cell_meta[c]
            bcl2 = gene_scores["BCL2"].get(c, float("nan"))
            mcl1 = gene_scores["MCL1"].get(c, float("nan"))
            nampt = gene_scores["NAMPT"].get(c, float("nan"))
            gpx4 = gene_scores["GPX4"].get(c, float("nan"))
            print(f"  {nm:14s} ({c}) | IDH1={idh1[c]:+.3f} | BCL2={bcl2:+.3f} | MCL1={mcl1:+.3f} | NAMPT={nampt:+.3f} | GPX4={gpx4:+.3f} | {tis} / {dis}")

    rows = []
    print(f"\n{'Gene':8s} | {'Pan%':6s} {'PanMed':7s} | {'CNS%':6s} {'CNSMed':7s} | {'AML%':6s} {'AMLMed':7s} | {'CCA%':6s} {'CCAMed':7s} | {'r_Pan':6s} {'r_CNS':6s}")
    for sym in GENES:
        sm = gene_scores[sym]
        vp = [sm[c] for c in all_lines if c in sm]
        vc = [sm[c] for c in cns_lines if c in sm]
        va = [sm[c] for c in myeloid_lines if c in sm]
        vb = [sm[c] for c in biliary_lines if c in sm]

        common_all = [c for c in all_lines if c in sm]
        common_cns = [c for c in cns_lines if c in sm]
        common_aml = [c for c in myeloid_lines if c in sm]
        common_cca = [c for c in biliary_lines if c in sm]

        r_all = pearson([idh1[c] for c in common_all], [sm[c] for c in common_all])
        r_cns = pearson([idh1[c] for c in common_cns], [sm[c] for c in common_cns])
        r_aml = pearson([idh1[c] for c in common_aml], [sm[c] for c in common_aml])
        r_cca = pearson([idh1[c] for c in common_cca], [sm[c] for c in common_cca])

        row = {
            "gene": sym,
            "pancancer_n": len(vp),
            "pancancer_dep_pct": round(100.0 * sum(v < -0.5 for v in vp) / len(vp), 1) if vp else 0.0,
            "pancancer_median": round(statistics.median(vp), 4) if vp else 0.0,
            "cns_glioma_n": len(vc),
            "cns_glioma_dep_pct": round(100.0 * sum(v < -0.5 for v in vc) / len(vc), 1) if vc else 0.0,
            "cns_glioma_median": round(statistics.median(vc), 4) if vc else 0.0,
            "myeloid_aml_n": len(va),
            "myeloid_aml_dep_pct": round(100.0 * sum(v < -0.5 for v in va) / len(va), 1) if va else 0.0,
            "myeloid_aml_median": round(statistics.median(va), 4) if va else 0.0,
            "biliary_cca_n": len(vb),
            "biliary_cca_dep_pct": round(100.0 * sum(v < -0.5 for v in vb) / len(vb), 1) if vb else 0.0,
            "biliary_cca_median": round(statistics.median(vb), 4) if vb else 0.0,
            "pearson_r_IDH1_pancancer": round(r_all, 4),
            "pearson_r_IDH1_cns": round(r_cns, 4),
            "pearson_r_IDH1_myeloid": round(r_aml, 4),
            "pearson_r_IDH1_biliary": round(r_cca, 4),
        }
        rows.append(row)
        print(
            f"{sym:8s} | {row['pancancer_dep_pct']:5.1f}% {row['pancancer_median']:+7.3f} | "
            f"{row['cns_glioma_dep_pct']:5.1f}% {row['cns_glioma_median']:+7.3f} | "
            f"{row['myeloid_aml_dep_pct']:5.1f}% {row['myeloid_aml_median']:+7.3f} | "
            f"{row['biliary_cca_dep_pct']:5.1f}% {row['biliary_cca_median']:+7.3f} | "
            f"{row['pearson_r_IDH1_pancancer']:+6.3f} {row['pearson_r_IDH1_cns']:+6.3f}"
        )

    out_csv = BASE_DIR / "depmap_idh1_codependencies.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {len(rows)} gene rows to {out_csv}")


if __name__ == "__main__":
    main()

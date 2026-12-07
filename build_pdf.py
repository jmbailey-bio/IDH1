"""Compile IDH1_Verified_AI_Target_Triage_Preprint.md into a typeset 300-DPI preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "IDH1_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "IDH1_Verified_AI_Target_Triage_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_IDH1_DepMap_and_GEO_Audit.png": (
        "Figure 1. Broad DepMap Three-Lineage Essentiality and Four-Cohort Human IDH1-Mutant Transcriptome Audit. "
        "(A) Broad DepMap CRISPR essentiality rates (geneEffect < −0.5) across CNS/Diffuse Glioma (N = 71), Myeloid/AML "
        "(N = 32), and Biliary Tract (N = 35: 28 IPNB, 6 ICPN, 1 mixed HCC–iCCA; 1,208 pan-cancer lines total) showing "
        "0.0% acute dependency for neomorphic IDH1/IDH2/DNMT3A/TET2 across all three lineages alongside sharp therapeutic "
        "splits: AML-restricted BCL2 (28.1% vs. 0.0% CNS/Biliary) and NAMPT (93.8%) versus pan-essential solid-tumor "
        "dominance of BCL2L1 (80.3%/91.4%), GPX4 (81.7% CNS), DNMT1 (73.2%/68.6%), and MCL1 (67.6%/51.4%). (B) Empirical "
        "log2FC heatmap across N = 80 human IDH1-mutant profiles (GSE232312 perioperative glioma biopsy† vorasidenib vs. "
        "ivosidenib [all single-gene q > 0.05], GSE264723 MGG152 R132H glioma, GSE264632 SNU1079 R132C CCA, and GSE146503 "
        "primary R132C AML PDX [FPKM]), refuting CellGemma's +AURKA/+CENPA/+CDC20 mitotic hallucination while validating "
        "basal GFAP (+3.06**)/SOX10 (+2.24*) glial differentiation, cGAS–STING–ISG15–CXCL10 innate immunity (including "
        "incremental shifts above IFNγ alone: CXCL10 +6.71** in MGG152 and STING1 +3.44** in SNU1079), and compensatory solid-tumor MCL1/BCL2L1 escape."
    ),
    "figures/Figure2_IDH1_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Indication-Stratified OpenFDA FAERS Active Comparators, Disjoint Contrasts, and Stratified Real-World DDIs. "
        "(A) Report-level suspect ROR (95% CI, log scale) stratified strictly within Glioma (N = 20,366, excluding generic brain "
        "neoplasms), AML (N = 66,005, excluding CML), and CCA (N = 9,546), demonstrating vorasidenib's dominance in glioma Broad "
        "DILI (50.4%, ROR 17.84), Transaminases (33.2%, ROR 16.08), and Severe Liver Injury (31.6%, ROR 15.81; 34/99 100%-EU/FR/CH "
        "HEPATIC CYTOLYSIS codings, leaving 65 without cytolysis and 66 with ≥1 other qualifying severe-DILI PT), refutation of "
        "global seizure confounding (ROR 8.24 global vs. 1.18 glioma), and ivosidenib's AML/CCA QTc (ROR 4.52/15.50; 0/77 TdP) and "
        "AML Differentiation Syndrome (ROR 9.36; global all-cause death flag 31/100 [31.0%], AML report-level 27/87 [31.0%]) "
        "liabilities. (B) Exact two-sided Fisher contrasts using strictly disjoint glioma arms (vorasidenib vs. ivosidenib DILI OR "
        "88.10, p = 1.73e-20; vs. temozolomide OR 19.32, p = 3.10e-85; seizure OR 1.11, p = 1.000 NS), glioma vorasidenib + Any "
        "AED DILI (OR 1.69, p = 0.052 NS), and strictly AML-stratified ivosidenib DDIs (QTc co-drugs OR 5.04, p = 9.93e-08; azole "
        "CYP3A4i OR 4.22, p = 6.80e-06; AZA/VEN neutropenia OR 6.97, p = 2.63e-23; DS OR 2.02, p = 0.002)."
    ),
    "figures/Figure3_IDH1_3D_Homodimer_and_PROTAC_Map.png": (
        "Figure 3. 2.05–3.00 Å Mutant IDH1 Homodimer Dual-Subunit Lysine Geometry and RDKit Physicochemical Space. "
        "(A) 160-point Fibonacci Shrake–Rupley side-chain SASA vs. exit-atom distance to lysine NZ amines (≤30 Å cutoff, "
        "loaded exclusively from tracked idh1_pdb_lysines.csv) across intact biological homodimers PDB 6U4J (olutasidenib C3, "
        "26.2% SASA, 16 Primary + 9 Partner lysines, but 2.51–2.78 Å A:ASP279 clash along rigid C3 vector), 8T7O (ivosidenib "
        "C18, 96.3% SASA, >4.3 Å clearance, 23 lysines), and July 2026 covalent 36UJ (LY3410738 C18, 87.2% SASA, >5.5 Å "
        "clearance, 15 lysines), contrasting with vorasidenib's homodimer-interface entombment in 6VEI (C13 0.0% intact dimer "
        "vs. 89.4% monomer ablation). (B) RDKit exact TPSA vs. Crippen cLogP contrasting Ro5 passive-BBB clinical scaffolds "
        "(vorasidenib TPSA 75.6 Å², olutasidenib 90.7 Å² / MPO* 5.02) against six offline CCD- and CIP-verified BasN = 0 "
        "PROTACs led in compactness by IDH1-PROTAC-3 (Oluta-CRBN; MW 737.2 Da, TPSA 180.7 Å², intact-BBB limited; Wager MPO* "
        "saturates above 500 Da / 120 Å²)."
    ),
    "figures/Figure4_IDH1_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Clinical Mutant-IDH1 Inhibitors and Six Anchored IDH1 PROTACs. "
        "(A) Top row depicts exact RCSB CCD structures for vorasidenib (6VEI 9UO), olutasidenib (6U4J PWV), ivosidenib "
        "(8T7O IV3), and S280F-active safusidenib (7PJN 7SU). (B) Bottom three rows (uniformly scaled bond length) depict "
        "Series 1 dimer-gated vorasidenib C13 controls (IDH1-PROTAC-1/2; 0.0% intact-dimer SASA), Series 2 compact "
        "intrasubunit olutasidenib C3 benchmarks (IDH1-PROTAC-3 CRBN 737.2 Da and non-IMiD VHL IDH1-PROTAC-4 839.4 Da; "
        "A:ASP279 clash/remodeling, intact-BBB limited), and Series 3 wide-portal ivosidenib C18 systemic AML/CCA designs "
        "(IDH1-PROTAC-5/6; RDKit CIP-verified exact trans-(2S,3S)-3-oxypyroglutamide, 96.3% dimer SASA, >4.3 Å clearance)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_IDH1_DepMap_and_GEO_Audit\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_IDH1_DepMap_and_GEO_Audit.png", 3.55),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_IDH1_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_IDH1_Stratified_FAERS_Forest_Plot.png", 3.65),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_IDH1_3D_Homodimer_and_PROTAC_Map\.png</a>, and <strong>Figure 4</strong>, <a[^>]*>Figure4_IDH1_PROTAC_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_IDH1_3D_Homodimer_and_PROTAC_Map.png", 3.55),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    marker = "<h3>4.3 Limitations"
    assert marker in html, "Missing Section 4.3 marker for Figure 4 placement"
    fig4_html = make_figure_html("figures/Figure4_IDH1_PROTAC_2D_Structures.png", 4.85)
    html = html.replace(marker, fig4_html + "\n" + marker, 1)
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table [34]\.)", r'<p class="table-title table-title-break">\1', html)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>([†\*]|MPO\\?\*)", r'<p class="table-footnote"><em>\1', html)
    # Remove horizontal rule directly preceding Section 5 so no orphan <hr/> page ever forms before sec-break
    html = re.sub(
        r"(?:<hr\s*/?>\s*)?<h2>5\. Data &amp; Code Availability</h2>\s*<p>",
        '<h2 class="sec-break">5. Data &amp; Code Availability</h2>\n<p class="left-para">',
        html,
        count=1,
    )

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Prevent mid-CI wrapping inside Table 3 by wrapping every (lo–hi) CI in white-space:nowrap
    def fix_tbl3(m):
        block = m.group(0)
        block = re.sub(
            r"\((\d+\.\d+–\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            block,
        )
        return block

    html = re.sub(r'<table class="tbl tbl-3">.*?</table>', fix_tbl3, html, flags=re.DOTALL)

    # Keep short <code> pills (<= 22 visible chars, not Table 4 SMILES) non-wrapping so minus signs & PMIDs never orphan
    def wrap_short_code(m):
        inner = m.group(1)
        if len(inner) <= 22 and " " not in inner.replace("\u00a0", ""):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.50in 0.54in 0.56in 0.54in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.45pt;
  line-height: 1.345;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 13.0pt;
  line-height: 1.22;
  color: #0f172a;
  margin: 0 0 7pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.6pt;
  color: #0f172a;
  margin: 9.5pt 0 4.5pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h2.sec-break {
  break-before: page;
  page-break-before: always;
  margin-top: 0;
}
h3 {
  font-size: 9.3pt;
  color: #1e3a8a;
  margin: 7.5pt 0 3pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.8pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.40; }
p.left-para { text-align: left; hyphens: none; }
p.table-title { margin: 7.5pt 0 2.5pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-title-break { break-before: page; page-break-before: always; margin-top: 0; }
p.table-footnote { font-size: 7.0pt; line-height: 1.28; color: #334155; text-align: left; hyphens: none; margin: -4pt 0 7pt 0; break-inside: avoid; page-break-inside: avoid; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 7pt 0; }
ul, ol { margin: 2.5pt 0 5.5pt 0; padding-left: 16pt; }
li { margin-bottom: 2.2pt; text-align: left; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.3pt;
  background: #f1f5f9;
  padding: 0.5pt 1.9pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; white-space: nowrap; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 4.5pt 0 9.5pt 0;
  font-size: 6.95pt;
  line-height: 1.26;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 3.3pt 3.5pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 2.9pt 3.5pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 17%; }
table.tbl-1 th:nth-child(2) { width: 18%; }
table.tbl-1 th:nth-child(3) { width: 25%; }
table.tbl-1 th:nth-child(4) { width: 25%; }
table.tbl-1 th:nth-child(5) { width: 15%; }

/* Table 2: 8 columns (Gene + 7 GEO arms) */
table.tbl-2 { font-size: 5.95pt; margin-bottom: 5.5pt; }
table.tbl-2 th, table.tbl-2 td { padding: 1.55pt 2.1pt; }
table.tbl-2 th:nth-child(1) { width: 14.6%; }
table.tbl-2 th:nth-child(n+2) { width: 12.2%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 6 columns (Stratum/Drug + 5 AE clusters) */
table.tbl-3 { font-size: 6.5pt; }
table.tbl-3 th:nth-child(1) { width: 17.5%; }
table.tbl-3 th:nth-child(n+2) { width: 16.5%; }

/* Table 4: 10 columns (RDKit PROTACs + SMILES) */
table.tbl-4 { font-size: 5.85pt; line-height: 1.19; }
table.tbl-4 th, table.tbl-4 td { padding: 2.1pt 2.5pt; }
table.tbl-4 code { font-size: 5.05pt; padding: 0.2pt 0.8pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 12.6%; }
table.tbl-4 th:nth-child(2) { width: 10.6%; }
table.tbl-4 th:nth-child(3) { width: 25.4%; }
table.tbl-4 th:nth-child(4) { width: 6.6%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.2%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.2%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 4.0%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.0%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 4.4%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 21.0%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+9),
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { white-space: nowrap; }
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

figure.pub-fig {
  margin: 7pt 0 9pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 4pt auto; }
figure.pub-fig figcaption { font-size: 7.25pt; line-height: 1.31; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>IDH1 Verified AI Target-Triage Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()

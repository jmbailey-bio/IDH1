"""Global, Glioma-stratified, AML-stratified, and Cholangiocarcinoma-stratified OpenFDA FAERS pharmacovigilance, Fisher DDI, deduplicated case-level severity/duration, and full-text 2026 FDA-label audit for mutant IDH1 inhibitors."""

import csv
import json
import math
import re
import ssl
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime
from pathlib import Path

from scipy.stats import fisher_exact

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
API_LABEL = "https://api.fda.gov/drug/label.json"

DRUGS = [
    ("vorasidenib",  'patient.drug.openfda.generic_name:"vorasidenib"'),
    ("ivosidenib",   'patient.drug.openfda.generic_name:"ivosidenib"'),
    ("olutasidenib", 'patient.drug.openfda.generic_name:"olutasidenib"'),
    ("enasidenib",   'patient.drug.openfda.generic_name:"enasidenib"'),
    ("temozolomide", 'patient.drug.openfda.generic_name:"temozolomide"'),
    ("lomustine",    'patient.drug.openfda.generic_name:"lomustine"'),
]

SEVERE_LIVER_PTS = [
    "DRUG-INDUCED LIVER INJURY",
    "HEPATIC FAILURE",
    "ACUTE HEPATIC FAILURE",
    "HEPATOTOXICITY",
    "HEPATIC NECROSIS",
    "FULMINANT HEPATITIS",
    "AUTOIMMUNE HEPATITIS",
    "HEPATITIS",
    "HEPATITIS ACUTE",
    "LIVER INJURY",
    "CHOLESTATIC LIVER INJURY",
    "HEPATIC CYTOLYSIS",
    "HEPATIC FUNCTION ABNORMAL",
    "JAUNDICE",
]

TRANSAMINASE_PTS = [
    "ALANINE AMINOTRANSFERASE INCREASED",
    "ASPARTATE AMINOTRANSFERASE INCREASED",
    "TRANSAMINASES INCREASED",
    "HEPATIC ENZYME INCREASED",
    "LIVER FUNCTION TEST INCREASED",
    "LIVER FUNCTION TEST ABNORMAL",
    "GAMMA-GLUTAMYLTRANSFERASE INCREASED",
    "BLOOD BILIRUBIN INCREASED",
    "HYPERBILIRUBINAEMIA",
]

AE_CLUSTERS = {
    "Severe_Liver_Injury": SEVERE_LIVER_PTS,
    "Transaminase_Elevation": TRANSAMINASE_PTS,
    "Broad_Hepatotoxicity_DILI": SEVERE_LIVER_PTS + TRANSAMINASE_PTS,
    "Seizure_Epilepsy": [
        "SEIZURE",
        "EPILEPSY",
        "GENERALISED TONIC-CLONIC SEIZURE",
        "PARTIAL SEIZURES",
        "STATUS EPILEPTICUS",
        "COMPLEX PARTIAL SEIZURES",
        "SIMPLE PARTIAL SEIZURES",
        "CONVULSION",
        "TONIC CLONIC MOVEMENTS",
    ],
    "QTc_TdP": [
        "ELECTROCARDIOGRAM QT PROLONGED",
        "TORSADE DE POINTES",
        "LONG QT SYNDROME",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "ELECTROCARDIOGRAM QT CORRECTED INTERVAL PROLONGED",
    ],
    "Diff_Syndrome": [
        "DIFFERENTIATION SYNDROME",
        "RETINOIC ACID SYNDROME",
    ],
    "Neutropenia_FN": [
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
    ],
    "Fatigue_Neurotoxicity": [
        "FATIGUE",
        "ASTHENIA",
        "HEADACHE",
        "SOMNOLENCE",
        "COGNITIVE DISORDER",
        "MEMORY IMPAIRMENT",
        "APHASIA",
        "DIZZINESS",
    ],
}

# Strict case-insensitive indication stratification filters (OpenFDA tokenizes drugindication case-insensitively)
GLIOMA_IND = (
    'patient.drug.drugindication:"glioma" OR '
    'patient.drug.drugindication:"astrocytoma" OR '
    'patient.drug.drugindication:"oligodendroglioma" OR '
    'patient.drug.drugindication:"glioblastoma" OR '
    'patient.drug.drugindication:"oligoastrocytoma"'
)
AML_IND = (
    '(patient.drug.drugindication:"acute myeloid" OR '
    'patient.drug.drugindication:"acute myelogenous" OR '
    'patient.drug.drugindication:"acute promyelocytic" OR '
    'patient.drug.drugindication:"acute monocytic" OR '
    'patient.drug.drugindication:"acute myelomonocytic") '
    'AND NOT (patient.drug.drugindication:"chronic myeloid" OR '
    'patient.drug.drugindication:"chronic myelogenous")'
)
CCA_IND = (
    'patient.drug.drugindication:"cholangiocarcinoma" OR '
    'patient.drug.drugindication:"bile duct cancer" OR '
    'patient.drug.drugindication:"biliary tract cancer"'
)

# Concomitant medication classes for DDI Fisher tests
EIAED_HEPATOTOX_Q = (
    'patient.drug.openfda.generic_name:"carbamazepine" OR '
    'patient.drug.openfda.generic_name:"phenytoin" OR '
    'patient.drug.openfda.generic_name:"phenobarbital" OR '
    'patient.drug.openfda.generic_name:"primidone" OR '
    'patient.drug.openfda.generic_name:"valproic acid" OR '
    'patient.drug.openfda.generic_name:"divalproex sodium" OR '
    'patient.drug.openfda.generic_name:"valproate sodium"'
)
NON_IND_AED_Q = (
    'patient.drug.openfda.generic_name:"levetiracetam" OR '
    'patient.drug.openfda.generic_name:"lacosamide"'
)
CYP3A_AED_Q = (
    'patient.drug.openfda.generic_name:"clobazam" OR '
    'patient.drug.openfda.generic_name:"carbamazepine" OR '
    'patient.drug.openfda.generic_name:"zonisamide" OR '
    'patient.drug.openfda.generic_name:"perampanel"'
)
ANY_AED_Q = f"({EIAED_HEPATOTOX_Q}) OR ({NON_IND_AED_Q}) OR ({CYP3A_AED_Q}) OR patient.drug.openfda.generic_name:\"lamotrigine\" OR patient.drug.openfda.generic_name:\"topiramate\" OR patient.drug.openfda.generic_name:\"brivaracetam\""
CYP1A2_INH_Q = (
    'patient.drug.openfda.generic_name:"ciprofloxacin" OR '
    'patient.drug.openfda.generic_name:"fluvoxamine" OR '
    'patient.drug.openfda.generic_name:"amiodarone" OR '
    'patient.drug.openfda.generic_name:"mexiletine" OR '
    'patient.drug.openfda.generic_name:"propafenone"'
)
CYP1A2_IND_Q = (
    'patient.drug.openfda.generic_name:"omeprazole" OR '
    'patient.drug.openfda.generic_name:"carbamazepine" OR '
    'patient.drug.openfda.generic_name:"phenytoin" OR '
    'patient.drug.openfda.generic_name:"phenobarbital" OR '
    'patient.drug.openfda.generic_name:"rifampin"'
)
ACETAMINOPHEN_Q = 'patient.drug.openfda.generic_name:"acetaminophen"'
AZOLE_CYP3A_Q = (
    'patient.drug.openfda.generic_name:"posaconazole" OR '
    'patient.drug.openfda.generic_name:"voriconazole" OR '
    'patient.drug.openfda.generic_name:"fluconazole" OR '
    'patient.drug.openfda.generic_name:"itraconazole" OR '
    'patient.drug.openfda.generic_name:"isavuconazonium sulfate"'
)
QTC_CODRUG_Q = (
    f"({AZOLE_CYP3A_Q}) OR "
    'patient.drug.openfda.generic_name:"ondansetron" OR '
    'patient.drug.openfda.generic_name:"levofloxacin" OR '
    'patient.drug.openfda.generic_name:"ciprofloxacin" OR '
    'patient.drug.openfda.generic_name:"moxifloxacin" OR '
    'patient.drug.openfda.generic_name:"amiodarone" OR '
    'patient.drug.openfda.generic_name:"haloperidol"'
)
AML_COMBO_Q = (
    'patient.drug.openfda.generic_name:"azacitidine" OR '
    'patient.drug.openfda.generic_name:"venetoclax"'
)
DEXAMETHASONE_Q = 'patient.drug.openfda.generic_name:"dexamethasone"'


def fetch_json(url: str, retries: int = 5):
    """Fail-fast OpenFDA fetcher: ONLY explicit HTTP 404 code=='NOT_FOUND' with 'No matches found' returns 0."""
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-idh1/1.0"})
            with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code = ""
                err_msg = ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and "No matches found" in err_msg:
                    return {"meta": {"results": {"total": 0}}, "results": []}
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
            else:
                last_err = e
            time.sleep(0.8 * (attempt + 1))
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def faers_count(search_q: str) -> int:
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url)
    time.sleep(0.16)
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Invalid OpenFDA count response (missing meta.results.total) for {url}: {str(d)[:200]}")
    return int(meta_res["total"])


def ae_expr(terms):
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{t}"' for t in terms)


def stats_2x2(a, n_drug, n_ae, n_tot):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_tot - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0:
        return pct, None, None, None, None, None
    if b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and (c + d) and c) else None
    e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
    ic = math.log2((a + 0.5) / (e_val + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    return pct, ror, lo, hi, prr, ic025


def run_cohort(cohort_name: str, base_filter: str, drugs_subset=None):
    n_tot = faers_count(base_filter) if base_filter else faers_count("_exists_:safetyreportid")
    print(f"\n=== {cohort_name} (N = {n_tot:,}) ===")
    ae_totals = {}
    for ae_name, terms in AE_CLUSTERS.items():
        q = f"({base_filter}) AND ({ae_expr(terms)})" if base_filter else f"({ae_expr(terms)})"
        ae_totals[ae_name] = faers_count(q)

    rows = []
    use_drugs = drugs_subset if drugs_subset is not None else DRUGS
    for dname, dq in use_drugs:
        # Report-level suspect filter (drugcharacterization:1 denotes Suspect in OpenFDA FAERS)
        ps_q = f"({dq} AND patient.drug.drugcharacterization:1)"
        full_d = f"({base_filter}) AND {ps_q}" if base_filter else ps_q
        n_drug = faers_count(full_d)
        for ae_name, terms in AE_CLUSTERS.items():
            a = faers_count(f"{full_d} AND ({ae_expr(terms)})") if n_drug else 0
            pct, ror, lo, hi, prr, ic025 = stats_2x2(a, n_drug, ae_totals[ae_name], n_tot)
            sig = "STRONG" if (a >= 3 and lo is not None and lo > 1.0 and prr is not None and prr >= 2.0 and ic025 > 0) else (
                "SIGNAL" if (a >= 3 and lo is not None and lo > 1.0) else "NONE"
            )
            rstr = f"{ror:.2f} ({lo:.2f}-{hi:.2f})" if ror is not None else "n/a"
            icstr = f"{ic025:+.2f}" if ic025 is not None else "n/a"
            print(f"  {dname:13s} | {ae_name:25s} | a={a:5d}/{n_drug:6d} ({pct:5.2f}%) | ROR={rstr:20s} | IC025={icstr:6s} | {sig}")
            rows.append({
                "section": "disproportionality",
                "cohort": cohort_name,
                "drug": dname,
                "comparator": "",
                "ae": ae_name,
                "a": a,
                "n_drug": n_drug,
                "n_ae_or_comp_a": ae_totals[ae_name],
                "n_cohort_or_comp_n": n_tot,
                "pct": round(pct, 6),
                "comp_pct": "",
                "ror_or_or": round(ror, 6) if ror is not None else "",
                "ci_lo": round(lo, 6) if lo is not None else "",
                "ci_hi": round(hi, 6) if hi is not None else "",
                "prr": round(prr, 6) if prr is not None else "",
                "ic025": round(ic025, 6) if ic025 is not None else "",
                "fisher_p": "",
                "signal": sig,
            })
    return rows


def fisher_ddi(cohort_label: str, label: str, comp_label: str, ae_name: str, q_exp: str, q_ref: str):
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    n1 = faers_count(q_exp)
    a1 = faers_count(f"({q_exp}) AND ({ae_q})") if n1 else 0
    n2 = faers_count(q_ref)
    a2 = faers_count(f"({q_ref}) AND ({ae_q})") if n2 else 0
    b1, b2 = max(0, n1 - a1), max(0, n2 - a2)
    pct1 = 100.0 * a1 / n1 if n1 else 0.0
    pct2 = 100.0 * a2 / n2 if n2 else 0.0
    if n1 == 0 or n2 == 0:
        orr, pval, lo, hi = None, None, None, None
    else:
        orr, pval = fisher_exact([[a1, b1], [a2, b2]], alternative="two-sided")
        if a1 > 0 and b1 > 0 and a2 > 0 and b2 > 0:
            se = math.sqrt(1.0 / a1 + 1.0 / b1 + 1.0 / a2 + 1.0 / b2)
            lo = math.exp(math.log(orr) - 1.96 * se)
            hi = math.exp(math.log(orr) + 1.96 * se)
        else:
            aa, bb, cc, dd = a1 + 0.5, b1 + 0.5, a2 + 0.5, b2 + 0.5
            r_adj = (aa * dd) / (bb * cc)
            se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
            lo = math.exp(math.log(r_adj) - 1.96 * se)
            hi = math.exp(math.log(r_adj) + 1.96 * se)
    sig = "SIGNIFICANT" if (pval is not None and pval < 0.05) else "NS"
    or_s = f"{orr:.2f}" if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else "n/a")
    p_s = f"{pval:.3e}" if pval is not None else "n/a"
    print(f"  DDI [{cohort_label:18s}] {label:28s} vs {comp_label:26s} | {ae_name:25s} | {a1}/{n1} ({pct1:5.2f}%) vs {a2}/{n2} ({pct2:5.2f}%) | OR={or_s} p={p_s}")
    return {
        "section": "ddi_fisher",
        "cohort": cohort_label,
        "drug": label,
        "comparator": comp_label,
        "ae": ae_name,
        "a": a1,
        "n_drug": n1,
        "n_ae_or_comp_a": a2,
        "n_cohort_or_comp_n": n2,
        "pct": round(pct1, 6),
        "comp_pct": round(pct2, 6),
        "ror_or_or": round(orr, 6) if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else ""),
        "ci_lo": round(lo, 6) if lo is not None else "",
        "ci_hi": round(hi, 6) if hi is not None else "",
        "prr": "",
        "ic025": "",
        "fisher_p": f"{pval:.4e}" if pval is not None else "",
        "signal": sig,
    }


def parse_yyyymmdd(s):
    if not s or len(str(s)) < 8:
        return None
    try:
        return datetime.strptime(str(s)[:8], "%Y%m%d")
    except Exception:
        return None


def audit_case_level(drug_name: str, drug_q: str, ae_name: str, max_pages: int = 5, fetcher=None):
    """Deduplicate safetyreportid records; separate report-level vs drug-entry-level indication attribution and compute median start-to-stop/receipt duration."""
    fetch_fn = fetch_json if fetcher is None else fetcher
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    q = f"({drug_q} AND patient.drug.drugcharacterization:1) AND ({ae_q})"
    seen = {}
    total_reported = 0
    for page in range(max_pages):
        skip = page * 100
        url = f"{API_EVENT}?search={urllib.parse.quote(q)}&limit=100&skip={skip}"
        d = fetch_fn(url)
        if fetcher is None:
            time.sleep(0.16)
        meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
        if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
            raise RuntimeError(f"Invalid OpenFDA pagination response for {url}: {str(d)[:200]}")
        total_reported = int(meta_res["total"])
        res = d.get("results")
        if total_reported == 0:
            break
        if not isinstance(res, list):
            raise RuntimeError(f"Invalid OpenFDA results list for {url}: {str(d)[:200]}")
        if not res:
            if skip < min(total_reported, max_pages * 100):
                raise RuntimeError(
                    f"Malformed OpenFDA response: meta.results.total={total_reported} > skip={skip} "
                    f"but page {page + 1} returned empty results=[] for {url}"
                )
            break
        for rec in res:
            rid = rec.get("safetyreportid")
            if not rid:
                continue
            ver = int(rec.get("safetyreportversion") or 0)
            if rid not in seen or ver > seen[rid]["ver"]:
                death = str(rec.get("seriousnessdeath") or "0") == "1"
                hosp = str(rec.get("seriousnesshospitalization") or "0") == "1"
                lt = str(rec.get("seriousnesslifethreatening") or "0") == "1"
                country = (rec.get("occurcountry") or "UNSPECIFIED").upper()
                pts = {(rx.get("reactionmeddrapt") or "").upper() for rx in rec.get("patient", {}).get("reaction", [])}

                dur_days = None
                end_days = None
                rec_days = None
                rec_dt = parse_yyyymmdd(rec.get("receiptdate"))
                exact_drug_suspect = False
                ind_texts = []
                matched_ind_texts = []
                for dr in rec.get("patient", {}).get("drug", []):
                    ind = (dr.get("drugindication") or "").lower()
                    if ind:
                        ind_texts.append(ind)
                    gn = " ".join(dr.get("openfda", {}).get("generic_name", [])).lower()
                    mp = (dr.get("medicinalproduct") or "").lower()
                    if drug_name in gn or drug_name in mp:
                        if ind:
                            matched_ind_texts.append(ind)
                        if str(dr.get("drugcharacterization") or "") == "1":
                            exact_drug_suspect = True
                        st = parse_yyyymmdd(dr.get("drugstartdate"))
                        en_explicit = parse_yyyymmdd(dr.get("drugenddate"))
                        if st and en_explicit and 0 <= (en_explicit - st).days <= 1825 and end_days is None:
                            end_days = (en_explicit - st).days
                        if dur_days is None:
                            en = en_explicit or rec_dt
                            if st and en and 0 <= (en - st).days <= 1825:
                                dur_days = (en - st).days
                                if en_explicit is None:
                                    rec_days = dur_days

                ind_blob = " | ".join(ind_texts)
                m_blob = " | ".join(matched_ind_texts)
                gli_keys = ("glioma", "astrocytoma", "oligodendroglioma", "glioblastoma", "oligoastrocytoma")
                aml_keys = (
                    "acute myeloid",
                    "acute myelogenous",
                    "acute promyelocytic",
                    "acute monocytic",
                    "acute myelomonocytic",
                )
                cml_excl = ("chronic myeloid", "chronic myelogenous")
                cca_keys = ("cholangiocarcinoma", "bile duct", "biliary")

                seen[rid] = {
                    "ver": ver,
                    "death": death,
                    "hosp": hosp,
                    "lt": lt,
                    "days": dur_days,
                    "end_days": end_days,
                    "rec_days": rec_days if end_days is None else None,
                    "exact_suspect": exact_drug_suspect,
                    "country": country,
                    "glioma_entry": any(k in m_blob for k in gli_keys),
                    "glioma_report": any(k in ind_blob for k in gli_keys),
                    "aml_entry": any(k in m_blob for k in aml_keys) and not any(k in m_blob for k in cml_excl),
                    "aml_report": any(k in ind_blob for k in aml_keys) and not any(k in ind_blob for k in cml_excl),
                    "cca_entry": any(k in m_blob for k in cca_keys),
                    "cca_report": any(k in ind_blob for k in cca_keys),
                    "pts": sorted(pts),
                }
        if skip + 100 >= total_reported:
            break

    if total_reported > 0 and not seen:
        raise RuntimeError(
            f"Malformed OpenFDA pagination for {drug_name}/{ae_name}: total={total_reported} > 0 but 0 unique safetyreportids parsed"
        )

    n_uniq = len(seen)
    n_exact_susp = sum(v["exact_suspect"] for v in seen.values())
    n_death = sum(v["death"] for v in seen.values())
    n_hosp = sum(v["hosp"] for v in seen.values())
    n_lt = sum(v["lt"] for v in seen.values())
    days_list = [v["days"] for v in seen.values() if v["days"] is not None]
    end_list = [v["end_days"] for v in seen.values() if v["end_days"] is not None]
    rec_list = [v["rec_days"] for v in seen.values() if v["rec_days"] is not None]
    med_d = round(statistics.median(days_list), 1) if days_list else None
    med_end = round(statistics.median(end_list), 1) if end_list else None
    med_rec = round(statistics.median(rec_list), 1) if rec_list else None
    iqr_lo = round(statistics.quantiles(days_list, n=4)[0], 1) if len(days_list) >= 4 else None
    iqr_hi = round(statistics.quantiles(days_list, n=4)[2], 1) if len(days_list) >= 4 else None

    aml_rpt_cases = [v for v in seen.values() if v["aml_report"]]
    aml_ent_cases = [v for v in seen.values() if v["aml_entry"]]
    gli_rpt_cases = [v for v in seen.values() if v["glioma_report"]]
    cca_rpt_cases = [v for v in seen.values() if v["cca_report"]]

    pt_counts = Counter()
    for v in seen.values():
        for pt in AE_CLUSTERS[ae_name]:
            if pt in v["pts"]:
                pt_counts[pt] += 1

    countries = dict(Counter(v["country"] for v in seen.values()).most_common(6))
    summary = {
        "drug": drug_name,
        "ae": ae_name,
        "api_total": total_reported,
        "sampled_unique_ids": n_uniq,
        "exact_drug_suspect_n": n_exact_susp,
        "glioma_entry_n": sum(v["glioma_entry"] for v in seen.values()),
        "glioma_report_n": len(gli_rpt_cases),
        "aml_entry_n": len(aml_ent_cases),
        "aml_report_n": len(aml_rpt_cases),
        "cca_entry_n": sum(v["cca_entry"] for v in seen.values()),
        "cca_report_n": len(cca_rpt_cases),
        "fatal_n": n_death,
        "fatal_pct": round(100.0 * n_death / n_uniq, 1) if n_uniq else 0.0,
        "aml_report_fatal_n": sum(v["death"] for v in aml_rpt_cases),
        "aml_report_fatal_pct": round(100.0 * sum(v["death"] for v in aml_rpt_cases) / len(aml_rpt_cases), 1) if aml_rpt_cases else 0.0,
        "aml_entry_fatal_n": sum(v["death"] for v in aml_ent_cases),
        "aml_entry_fatal_pct": round(100.0 * sum(v["death"] for v in aml_ent_cases) / len(aml_ent_cases), 1) if aml_ent_cases else 0.0,
        "glioma_report_fatal_n": sum(v["death"] for v in gli_rpt_cases),
        "cca_report_fatal_n": sum(v["death"] for v in cca_rpt_cases),
        "hosp_n": n_hosp,
        "hosp_pct": round(100.0 * n_hosp / n_uniq, 1) if n_uniq else 0.0,
        "lifethreat_n": n_lt,
        "lifethreat_pct": round(100.0 * n_lt / n_uniq, 1) if n_uniq else 0.0,
        "duration_n": len(days_list),
        "missing_date_pct": round(100.0 * (n_uniq - len(days_list)) / n_uniq, 1) if n_uniq else 0.0,
        "median_start_to_stop_or_receipt_days": med_d,
        "iqr_days": f"{iqr_lo}-{iqr_hi}" if iqr_lo is not None else "",
        "enddate_duration_n": len(end_list),
        "median_start_to_end_days": med_end,
        "receipt_fallback_n": len(rec_list),
        "median_start_to_receipt_fallback_days": med_rec,
        "top_countries": countries,
        "pt_counts": dict(pt_counts.most_common(8)),
    }
    if drug_name == "vorasidenib" and ae_name == "Severe_Liver_Injury":
        hc = [v for v in seen.values() if "HEPATIC CYTOLYSIS" in v["pts"]]
        without_hc = [v for v in seen.values() if "HEPATIC CYTOLYSIS" not in v["pts"]]
        non_hc_pts = set(SEVERE_LIVER_PTS) - {"HEPATIC CYTOLYSIS"}
        other_qual_severe = [v for v in seen.values() if set(v["pts"]) & non_hc_pts]
        hc_and_other = [v for v in hc if set(v["pts"]) & non_hc_pts]
        summary["hepatic_cytolysis_n"] = len(hc)
        summary["hepatic_cytolysis_countries"] = dict(Counter(v["country"] for v in hc))
        summary["without_hepatic_cytolysis_global_n"] = len(without_hc)
        summary["without_hepatic_cytolysis_glioma_n"] = sum(v["glioma_report"] for v in without_hc)
        summary["hc_overlap_other_severe_n"] = len(hc_and_other)
        summary["hc_overlap_other_severe_pts"] = [sorted(set(v["pts"]) & non_hc_pts) for v in hc_and_other]
        summary["other_qualifying_severe_global_n"] = len(other_qual_severe)
        summary["other_qualifying_severe_glioma_n"] = sum(v["glioma_report"] for v in other_qual_severe)
        summary["other_qualifying_severe_hosp_n"] = sum(v["hosp"] for v in other_qual_severe)
        summary["other_qualifying_severe_lt_n"] = sum(v["lt"] for v in other_qual_severe)
        summary["other_qualifying_severe_fatal_n"] = sum(v["death"] for v in other_qual_severe)

    print(
        f"  CASE {drug_name:12s} | {ae_name:25s} | uniq={n_uniq:4d}/{total_reported:4d} (exact_susp={n_exact_susp}) | "
        f"entry(G/A/C)={summary['glioma_entry_n']}/{summary['aml_entry_n']}/{summary['cca_entry_n']} "
        f"rpt={summary['glioma_report_n']}/{summary['aml_report_n']}/{summary['cca_report_n']} | "
        f"fatal={n_death} ({summary['fatal_pct']}%; AML_rpt={summary['aml_report_fatal_n']}/{len(aml_rpt_cases)}) hosp={n_hosp} ({summary['hosp_pct']}%) | "
        f"med_dur={med_d}d (end={med_end}d n={len(end_list)}; rec={med_rec}d n={len(rec_list)}; miss={summary['missing_date_pct']}%)"
    )
    if pt_counts:
        print(f"       top PTs: {dict(pt_counts.most_common(6))}")
    return summary


def fetch_fda_labels():
    """Fetch FULL UNTRUNCATED 2025-2026 FDA Prescribing Information for VORANIGO, TIBSOVO, and REZLIDHIA."""
    labels = {}
    for brand, generic in [("VORANIGO", "vorasidenib"), ("TIBSOVO", "ivosidenib"), ("REZLIDHIA", "olutasidenib")]:
        q = f'openfda.brand_name:"{brand}"'
        d = fetch_json(f"{API_LABEL}?search={urllib.parse.quote(q)}&limit=1")
        time.sleep(0.18)
        res = d.get("results", [])
        if not res:
            raise RuntimeError(f"FDA label not found for {brand}/{generic}")
        rec = res[0]
        boxed = "\n".join(rec.get("boxed_warning") or [])
        sec2 = "\n".join(rec.get("dosage_and_administration") or [])
        sec5 = "\n".join(rec.get("warnings_and_cautions") or rec.get("warnings") or [])
        sec6 = "\n".join(rec.get("adverse_reactions") or [])
        sec7 = "\n".join(rec.get("drug_interactions") or [])
        sec8 = "\n".join(rec.get("use_in_specific_populations") or [])
        full_blob = "\n".join(
            "\n".join(v) for v in rec.values() if isinstance(v, list) and all(isinstance(x, str) for x in v)
        )

        def cp(txt, pat):
            return len(re.findall(pat, txt, flags=re.IGNORECASE))

        audit = {
            "brand": brand,
            "generic": generic,
            "effective_time": rec.get("effective_time", ""),
            "has_boxed_warning": bool(boxed.strip()),
            "boxed_len": len(boxed),
            "sec2_len": len(sec2),
            "sec5_len": len(sec5),
            "sec7_len": len(sec7),
            "full_text_len": len(full_blob),
            "hepatotoxicity_sec5_hits": cp(sec5, r"hepatotox|hepatic failure|hepatic necrosis|autoimmune hepatitis|transaminase"),
            "hepatotoxicity_full_hits": cp(full_blob, r"hepatotox|hepatic failure|hepatic necrosis|autoimmune hepatitis"),
            "sec6_ast_alt_bili_hits": cp(sec6, r"aspartate aminotransferase|alanine aminotransferase|\bAST\b|\bALT\b|bilirubin|hyperbilirubinemia"),
            "sec8_hepatic_impairment_hits": cp(sec8, r"hepatic impairment|child-pugh"),
            "qtc_sec5_hits": cp(sec5, r"\bQTc\b|QT interval|torsade"),
            "qtc_full_hits": cp(full_blob, r"\bQTc\b|QT interval|torsade"),
            "diff_syn_sec5_hits": cp(sec5, r"differentiation syndrome"),
            "gbs_sec5_hits": cp(sec5, r"guillain"),
            "seizure_full_hits": cp(full_blob, r"seizure|epilep|anticonvulsant|antiepileptic"),
            "cyp1a2_sec7_hits": cp(sec7, r"CYP1A2"),
            "cyp3a4_sec7_hits": cp(sec7, r"CYP3A4|CYP3A\b"),
            "smoking_tobacco_sec7_hits": cp(sec7, r"smoking|tobacco"),
            "azole_full_hits": cp(full_blob, r"posaconazole|voriconazole|fluconazole|itraconazole|ketoconazole"),
            "boxed_warning": boxed,
            "dosage_sec2": sec2,
            "warnings_sec5": sec5,
            "ddi_sec7": sec7,
        }
        labels[brand] = audit
        print(
            f"  LABEL {brand:9s} | eff={audit['effective_time']} | boxed={audit['has_boxed_warning']} | full={audit['full_text_len']}ch | "
            f"hep(s5/all)={audit['hepatotoxicity_sec5_hits']}/{audit['hepatotoxicity_full_hits']} s6Lab={audit['sec6_ast_alt_bili_hits']} s8Hep={audit['sec8_hepatic_impairment_hits']} | "
            f"QTc(s5/all)={audit['qtc_sec5_hits']}/{audit['qtc_full_hits']} | DS(s5)={audit['diff_syn_sec5_hits']} | "
            f"GBS(s5)={audit['gbs_sec5_hits']} | CYP1A2(s7)={audit['cyp1a2_sec7_hits']} CYP3A(s7)={audit['cyp3a4_sec7_hits']} "
            f"tobacco(s7)={audit['smoking_tobacco_sec7_hits']} | seizure(all)={audit['seizure_full_hits']}"
        )
    (CACHE_DIR / "fda_labels_full_audit.json").write_text(json.dumps(labels, indent=2), encoding="utf-8")
    return labels


def verify_pagination_guard():
    """Inline unit test: meta.results.total > 0 with empty page 1 results=[] MUST raise RuntimeError."""
    def malformed_page1(_url):
        return {"meta": {"results": {"total": 220}}, "results": []}

    raised = False
    try:
        audit_case_level(
            "vorasidenib",
            'patient.drug.openfda.generic_name:"vorasidenib"',
            "Broad_Hepatotoxicity_DILI",
            max_pages=2,
            fetcher=malformed_page1,
        )
    except RuntimeError as exc:
        assert "empty results=[]" in str(exc), f"Unexpected RuntimeError: {exc}"
        raised = True
    assert raised, "Pagination guard failed to raise RuntimeError when total=220 and page 1 results=[]"

    # Control: genuine zero-match response (total=0, results=[]) must succeed cleanly
    res_zero = audit_case_level(
        "vorasidenib",
        'patient.drug.openfda.generic_name:"vorasidenib"',
        "Diff_Syndrome",
        max_pages=2,
        fetcher=lambda _url: {"meta": {"results": {"total": 0}}, "results": []},
    )
    assert res_zero["api_total"] == 0 and res_zero["sampled_unique_ids"] == 0
    print("[PASS] FAERS empty-page pagination guard unit test verified (total=220, results=[] -> RuntimeError).")


def main():
    verify_pagination_guard()
    all_rows = []
    # 1. Global + Glioma-Only + AML-Only + CCA-Only Disproportionality
    all_rows.extend(run_cohort("Global_FAERS", ""))
    all_rows.extend(run_cohort("Glioma_Only", GLIOMA_IND))
    aml_drugs = [x for x in DRUGS if x[0] in ("ivosidenib", "olutasidenib", "enasidenib", "vorasidenib")]
    all_rows.extend(run_cohort("AML_Only", AML_IND, aml_drugs))
    cca_drugs = [x for x in DRUGS if x[0] in ("ivosidenib", "olutasidenib", "vorasidenib")]
    all_rows.extend(run_cohort("CCA_Only", CCA_IND, cca_drugs))

    # Log cross-indication overlaps for denominator transparency
    ov_aml_gli = faers_count(f"({AML_IND}) AND ({GLIOMA_IND})")
    ov_aml_cca = faers_count(f"({AML_IND}) AND ({CCA_IND})")
    ov_gli_cca = faers_count(f"({GLIOMA_IND}) AND ({CCA_IND})")
    print(f"\n=== CROSS-INDICATION OVERLAPS: AML&Glioma={ov_aml_gli}, AML&CCA={ov_aml_cca}, Glioma&CCA={ov_gli_cca} ===")

    # 2. Exact Two-Sided Fisher Real-World DDIs & Strictly Disjoint Head-to-Head Intra-Class Contrasts
    print("\n=== REAL-WORLD DDI & DISJOINT INTRA-CLASS FISHER EXACT TESTS ===")
    dmap = dict(DRUGS)

    ddi_specs = [
        # (a) Vorasidenib + AEDs (Global Any-Role AND Strictly Glioma-Stratified)
        # Note: Pooled-IDH1i EIAED/VPA vs NonInd_AED is intentionally excluded due to Simpson's paradox
        # mixing drug identity (older low-DILI ivosidenib/olutasidenib vs newer high-DILI vorasidenib) with AED era.
        ("RealWorld_AnyRole", "Vorasidenib+EIAED/VPA", "Vorasidenib+NonInd_AED", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND ({EIAED_HEPATOTOX_Q})",
         f"{dmap['vorasidenib']} AND ({NON_IND_AED_Q}) AND NOT ({EIAED_HEPATOTOX_Q})"),
        ("RealWorld_AnyRole", "Vorasidenib+EIAED/VPA", "Vorasidenib+NonInd_AED", "Seizure_Epilepsy",
         f"{dmap['vorasidenib']} AND ({EIAED_HEPATOTOX_Q})",
         f"{dmap['vorasidenib']} AND ({NON_IND_AED_Q}) AND NOT ({EIAED_HEPATOTOX_Q})"),
        ("Glioma_AnyRole", "Vorasidenib+EIAED/VPA", "Vorasidenib+NonInd_AED", "Broad_Hepatotoxicity_DILI",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND ({EIAED_HEPATOTOX_Q})",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND ({NON_IND_AED_Q}) AND NOT ({EIAED_HEPATOTOX_Q})"),
        ("Glioma_AnyRole", "Vorasidenib+EIAED/VPA", "Vorasidenib+NonInd_AED", "Seizure_Epilepsy",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND ({EIAED_HEPATOTOX_Q})",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND ({NON_IND_AED_Q}) AND NOT ({EIAED_HEPATOTOX_Q})"),

        # Vorasidenib + CYP3A-substrate AEDs (e.g. clobazam/carbamazepine) vs Non-Inducing AEDs -> Seizure & DILI
        ("RealWorld_AnyRole", "Vorasidenib+CYP3A_AED", "Vorasidenib+NonInd_AED", "Seizure_Epilepsy",
         f"{dmap['vorasidenib']} AND ({CYP3A_AED_Q})",
         f"{dmap['vorasidenib']} AND ({NON_IND_AED_Q}) AND NOT ({CYP3A_AED_Q})"),
        ("RealWorld_AnyRole", "Vorasidenib+Any_AED", "Vorasidenib_No_AED", "Seizure_Epilepsy",
         f"{dmap['vorasidenib']} AND ({ANY_AED_Q})",
         f"{dmap['vorasidenib']} AND NOT ({ANY_AED_Q})"),
        ("RealWorld_AnyRole", "Vorasidenib+Any_AED", "Vorasidenib_No_AED", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND ({ANY_AED_Q})",
         f"{dmap['vorasidenib']} AND NOT ({ANY_AED_Q})"),
        ("Glioma_AnyRole", "Vorasidenib+Any_AED", "Vorasidenib_No_AED", "Seizure_Epilepsy",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND ({ANY_AED_Q})",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND NOT ({ANY_AED_Q})"),
        ("Glioma_AnyRole", "Vorasidenib+Any_AED", "Vorasidenib_No_AED", "Broad_Hepatotoxicity_DILI",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND ({ANY_AED_Q})",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND NOT ({ANY_AED_Q})"),

        # (b) Vorasidenib + CYP1A2 inhibitors/inducers & Acetaminophen / Dexamethasone -> Hepatotoxicity
        ("RealWorld_AnyRole", "Vorasidenib+CYP1A2_Inh", "Vorasidenib_No_CYP1A2_Inh", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND ({CYP1A2_INH_Q})",
         f"{dmap['vorasidenib']} AND NOT ({CYP1A2_INH_Q})"),
        ("RealWorld_AnyRole", "Vorasidenib+CYP1A2_Ind", "Vorasidenib_No_CYP1A2_Ind", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND ({CYP1A2_IND_Q})",
         f"{dmap['vorasidenib']} AND NOT ({CYP1A2_IND_Q})"),
        ("RealWorld_AnyRole", "Vorasidenib+Acetaminophen", "Vorasidenib_No_APAP", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND ({ACETAMINOPHEN_Q})",
         f"{dmap['vorasidenib']} AND NOT ({ACETAMINOPHEN_Q})"),
        ("RealWorld_AnyRole", "Vorasidenib+Dexamethasone", "Vorasidenib_No_Dex", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND ({DEXAMETHASONE_Q})",
         f"{dmap['vorasidenib']} AND NOT ({DEXAMETHASONE_Q})"),

        # (c) Ivosidenib + Azole CYP3A4i, QTc Co-Drugs & AZA/VEN — STRICTLY AML-Stratified (plus Global QTc sensitivity)
        ("AML_AnyRole", "Ivosidenib+Azole_CYP3A4i", "Ivosidenib_No_Azole", "QTc_TdP",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND ({AZOLE_CYP3A_Q})",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND NOT ({AZOLE_CYP3A_Q})"),
        ("AML_AnyRole", "Ivosidenib+QTc_CoDrug", "Ivosidenib_No_QTc_CoDrug", "QTc_TdP",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND ({QTC_CODRUG_Q})",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND NOT ({QTC_CODRUG_Q})"),
        ("RealWorld_AnyRole", "Ivosidenib+Azole_CYP3A4i", "Ivosidenib_No_Azole", "QTc_TdP",
         f"{dmap['ivosidenib']} AND ({AZOLE_CYP3A_Q})",
         f"{dmap['ivosidenib']} AND NOT ({AZOLE_CYP3A_Q})"),
        ("RealWorld_AnyRole", "Ivosidenib+QTc_CoDrug", "Ivosidenib_No_QTc_CoDrug", "QTc_TdP",
         f"{dmap['ivosidenib']} AND ({QTC_CODRUG_Q})",
         f"{dmap['ivosidenib']} AND NOT ({QTC_CODRUG_Q})"),
        ("RealWorld_AnyRole", "Ivosidenib+Azole_CYP3A4i", "Ivosidenib_No_Azole", "Broad_Hepatotoxicity_DILI",
         f"{dmap['ivosidenib']} AND ({AZOLE_CYP3A_Q})",
         f"{dmap['ivosidenib']} AND NOT ({AZOLE_CYP3A_Q})"),
        ("AML_AnyRole", "Ivosidenib+AZA/VEN", "Ivosidenib_No_AZA/VEN", "Neutropenia_FN",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND ({AML_COMBO_Q})",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND NOT ({AML_COMBO_Q})"),
        ("AML_AnyRole", "Ivosidenib+AZA/VEN", "Ivosidenib_No_AZA/VEN", "Diff_Syndrome",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND ({AML_COMBO_Q})",
         f"({AML_IND}) AND {dmap['ivosidenib']} AND NOT ({AML_COMBO_Q})"),

        # (d) Strictly Mutually Exclusive (Disjoint) Head-to-Head Intra-Class Contrasts (Report-level Suspect; dual-drug reports excluded)
        ("HeadToHead_Global", "Vorasidenib", "Ivosidenib", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Global", "Vorasidenib", "Ivosidenib", "Severe_Liver_Injury",
         f"{dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Global", "Vorasidenib", "Ivosidenib", "Transaminase_Elevation",
         f"{dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Global", "Vorasidenib", "Ivosidenib", "Seizure_Epilepsy",
         f"{dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Global", "Ivosidenib", "Vorasidenib", "QTc_TdP",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})",
         f"{dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})"),
        ("HeadToHead_Global", "Ivosidenib", "Olutasidenib", "QTc_TdP",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['olutasidenib']})",
         f"{dmap['olutasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})"),
        ("HeadToHead_Global", "Vorasidenib", "Olutasidenib", "Broad_Hepatotoxicity_DILI",
         f"{dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['olutasidenib']})",
         f"{dmap['olutasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Global", "Olutasidenib", "Ivosidenib", "Broad_Hepatotoxicity_DILI",
         f"{dmap['olutasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['olutasidenib']})"),
        ("HeadToHead_Global", "Olutasidenib", "Ivosidenib", "Severe_Liver_Injury",
         f"{dmap['olutasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['olutasidenib']})"),
        ("HeadToHead_Global", "Ivosidenib", "Olutasidenib", "Diff_Syndrome",
         f"{dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['olutasidenib']})",
         f"{dmap['olutasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})"),
        ("HeadToHead_Glioma", "Vorasidenib_Glioma", "Ivosidenib_Glioma", "Broad_Hepatotoxicity_DILI",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"({GLIOMA_IND}) AND {dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Glioma", "Vorasidenib_Glioma", "Ivosidenib_Glioma", "Seizure_Epilepsy",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['ivosidenib']})",
         f"({GLIOMA_IND}) AND {dmap['ivosidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Glioma", "Vorasidenib_Glioma", "Temozolomide_Glioma", "Broad_Hepatotoxicity_DILI",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['temozolomide']})",
         f"({GLIOMA_IND}) AND {dmap['temozolomide']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Glioma", "Vorasidenib_Glioma", "Temozolomide_Glioma", "Seizure_Epilepsy",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['temozolomide']})",
         f"({GLIOMA_IND}) AND {dmap['temozolomide']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
        ("HeadToHead_Glioma", "Vorasidenib_Glioma", "Temozolomide_Glioma", "Neutropenia_FN",
         f"({GLIOMA_IND}) AND {dmap['vorasidenib']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['temozolomide']})",
         f"({GLIOMA_IND}) AND {dmap['temozolomide']} AND patient.drug.drugcharacterization:1 AND NOT ({dmap['vorasidenib']})"),
    ]

    for coh_lbl, lbl, clbl, ae, q1, q2 in ddi_specs:
        all_rows.append(fisher_ddi(coh_lbl, lbl, clbl, ae, q1, q2))

    # 3. Case-Level Deduplicated Severity, Indication Attribution & Start-to-Stop/Receipt Duration Audit
    print("\n=== CASE-LEVEL DEDUPLICATED SEVERITY & DURATION AUDIT ===")
    case_summaries = []
    case_specs = [
        ("vorasidenib",  "Broad_Hepatotoxicity_DILI"),
        ("vorasidenib",  "Severe_Liver_Injury"),
        ("vorasidenib",  "Transaminase_Elevation"),
        ("vorasidenib",  "Seizure_Epilepsy"),
        ("ivosidenib",   "Broad_Hepatotoxicity_DILI"),
        ("ivosidenib",   "Severe_Liver_Injury"),
        ("ivosidenib",   "QTc_TdP"),
        ("ivosidenib",   "Diff_Syndrome"),
        ("olutasidenib", "Broad_Hepatotoxicity_DILI"),
        ("olutasidenib", "Severe_Liver_Injury"),
        ("olutasidenib", "Diff_Syndrome"),
    ]
    for dname, ae in case_specs:
        case_summaries.append(audit_case_level(dname, dmap[dname], ae, max_pages=5))
    (CACHE_DIR / "case_level_severity.json").write_text(json.dumps(case_summaries, indent=2), encoding="utf-8")

    # 4. Full Untruncated 2025-2026 FDA Prescribing Information Audit
    print("\n=== OPENFDA PRESCRIBING INFORMATION (FULL UNTRUNCATED) ===")
    fetch_fda_labels()

    out_csv = BASE_DIR / "faers_idh1_results.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nSaved {len(all_rows)} rows to {out_csv}")


if __name__ == "__main__":
    main()

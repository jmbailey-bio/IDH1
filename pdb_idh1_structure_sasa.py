"""3D atomic-contact, dimer-interface vs. intrasubunit allosteric topology, Chain-B monomer-vs-homodimer coordinate ablation, and 160-pt Shrake-Rupley SASA audit across 9 human mutant IDH1 (O75874) PDB crystal structures."""

import csv
import json
import math
import shlex
import ssl
import urllib.request
from collections import defaultdict
from pathlib import Path

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47, "CL": 1.75, "BR": 1.85}
PROBE = 1.40


def fib_sphere(n: int = 160):
    pts = []
    phi = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        y = 1.0 - (i / float(n - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        th = phi * i
        pts.append((math.cos(th) * r, y, math.sin(th) * r))
    return pts


SPHERE = fib_sphere(160)


def download_cif(pid: str) -> Path:
    p = CACHE_DIR / f"{pid}.cif"
    if not p.exists():
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pid}.cif",
            headers={"User-Agent": "jmbailey-bio-idh1/1.0"},
        )
        with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def parse_cif_dimer(path: Path, target_comp: str, prim_chain: str, part_chain: str, lig_chain: str, lig_seq: str):
    """Parse intact biological homodimer (prim_chain + part_chain) and exact target ligand instance."""
    cols = []
    prot = []
    lig = []
    in_atom = False
    allowed_chains = {prim_chain, part_chain}

    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".")[1])
                in_atom = True
            elif in_atom and (s.startswith("#") or s.startswith("_") or s.startswith("loop_")):
                if prot or lig:
                    break
                in_atom = False
            elif in_atom and s:
                parts = shlex.split(s)
                if len(parts) < len(cols):
                    continue
                r = dict(zip(cols, parts))
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                el = r["type_symbol"].upper()
                if el == "H":
                    continue
                ch = r["auth_asym_id"]
                xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
                if r["group_PDB"] == "ATOM" and ch in allowed_chains:
                    try:
                        seq_id = int(r["auth_seq_id"])
                    except ValueError:
                        continue
                    prot.append((ch, r["label_comp_id"], seq_id, r["label_atom_id"], el, xyz))
                elif (
                    r["group_PDB"] == "HETATM"
                    and r["label_comp_id"] == target_comp
                    and ch == lig_chain
                    and r["auth_seq_id"] == lig_seq
                ):
                    lig.append((r["label_atom_id"], el, xyz))
    return prot, lig


def dist(a, b) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def sasa_atom(xyz, el: str, pool, skip=None) -> float:
    ri = VDW.get(el, 1.70) + PROBE
    tx, ty, tz = xyz
    nbrs = []
    for i, (nxyz, nr) in enumerate(pool):
        if i == skip:
            continue
        dx, dy, dz = nxyz[0] - tx, nxyz[1] - ty, nxyz[2] - tz
        md = ri + nr
        if dx * dx + dy * dy + dz * dz < md * md:
            nbrs.append((nxyz[0], nxyz[1], nxyz[2], nr * nr))
    exp = 0
    for ux, uy, uz in SPHERE:
        px, py, pz = tx + ri * ux, ty + ri * uy, tz + ri * uz
        occ = False
        for nx, ny, nz, nr2 in nbrs:
            if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < nr2:
                occ = True
                break
        if not occ:
            exp += 1
    return 4.0 * math.pi * ri * ri * (exp / len(SPHERE))


# Curated 9-entry human mutant IDH1 (O75874) intact biological homodimer suite:
# (pdb_id, res_A, method, rel_date, complex_desc, topology_class, lig_ccd, prim_ch, part_ch, lig_ch, lig_seq, exit_atom, exit_moiety)
STRUCTURES = [
    ("6VEI", 2.10, "X-ray", "2020-02-05", "IDH1 R132H + Vorasidenib/AG-881 (9UO)",
     "Dimer-Interface (1:2)", "9UO", "B", "A", "B", "502", "C13", "6-Chloropyridin-2-yl C4 (C13; entombed)"),
    ("6ADG", 3.00, "X-ray", "2018-09-05", "IDH1 R132H + Vorasidenib/AG-881 (9UO)",
     "Dimer-Interface (1:2)", "9UO", "A", "B", "A", "504", "C13", "6-Chloropyridin-2-yl C4 (C13; entombed)"),
    ("8T7O", 2.05, "X-ray", "2024-08-28", "IDH1 R132H + Ivosidenib/AG-120 (IV3)",
     "Dimer-Bridging (1:2)", "IV3", "B", "A", "A", "502", "C18", "Pyroglutamide Cbeta (C18; open portal)"),
    ("6U4J", 2.11, "X-ray", "2020-03-04", "IDH1 R132H + Olutasidenib/FT-2102 (PWV)",
     "Intrasubunit Allosteric (2:2)", "PWV", "A", "B", "A", "503", "C3", "6-Chloroquinolin-2-one C8 (C3; A:ASP279 vector clash)"),
    ("7PJN", 2.45, "X-ray", "2022-07-13", "IDH1 R132C/S280F + Safusidenib/DS-1001b (7SU)",
     "Intrasubunit S280F-Active (2:2)", "7SU", "B", "C", "B", "601", "C21", "2,4,6-Trichlorophenyl C5 (C21)"),
    ("36UJ", 2.44, "X-ray", "2026-07-22", "IDH1 R132H + Covalent LY3410738 (A1DLL)",
     "Covalent Cys269 Allosteric (2:2)", "A1DLL", "A", "B", "A", "502", "C18", "Piperazine solvent face (C18)"),
    ("6B0Z", 2.33, "X-ray", "2017-11-08", "IDH1 R132H + IDH305 (C81)",
     "Intrasubunit Allosteric (2:2)", "C81", "A", "C", "A", "502", "C26", "2-CF3-pyridin-4-yl C6 (C26)"),
    ("8T7N", 2.26, "X-ray", "2024-08-28", "IDH1 R132H + Pyridodiazepinone Cmpd 1 (ZT3)",
     "Intrasubunit Allosteric (2:2)", "ZT3", "A", "B", "A", "502", "C16", "tert-Butylphenyl solvent methyl (C16)"),
    ("6IO0", 2.20, "X-ray", "2019-10-30", "IDH1 R132C + DS-1001 Analog Cmpd A (AOU)",
     "Intrasubunit Allosteric (2:2)", "AOU", "A", "B", "A", "501", "C39", "Isoxazole isopropyl methyl (C39)"),
]

KEY_RES = [
    (124, "W124"),
    (127, "P127"),
    (128, "I128"),
    (132, "R132mut"),
    (267, "W267"),
    (269, "C269"),
    (277, "Q277"),
    (279, "D279"),
    (280, "S280_F280"),
]


def vec_norm(v):
    n = math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    return (v[0] / n, v[1] / n, v[2] / n) if n > 1e-9 else (0.0, 0.0, 0.0)


def vec_cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def exit_vector_clearance(ex_xyz, lig, prot):
    """Evaluate steric clearance (nearest protein heavy atom at 1.52 A and 2.80 A) along the idealized outward exit bond vector(s)."""
    nbrs = [xyz for anm, _, xyz in lig if xyz != ex_xyz and dist(ex_xyz, xyz) < 1.72]
    dirs = []
    if len(nbrs) == 2:
        u1 = vec_norm((nbrs[0][0] - ex_xyz[0], nbrs[0][1] - ex_xyz[1], nbrs[0][2] - ex_xyz[2]))
        u2 = vec_norm((nbrs[1][0] - ex_xyz[0], nbrs[1][1] - ex_xyz[1], nbrs[1][2] - ex_xyz[2]))
        bis = vec_norm((-u1[0] - u2[0], -u1[1] - u2[1], -u1[2] - u2[2]))
        dot = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1] + u1[2] * u2[2]))
        ang = math.degrees(math.acos(dot))
        if ang < 114.0:
            perp = vec_norm(vec_cross(u1, u2))
            c54, s54 = math.cos(math.radians(54.735)), math.sin(math.radians(54.735))
            dirs = [
                vec_norm((c54 * bis[0] + s54 * perp[0], c54 * bis[1] + s54 * perp[1], c54 * bis[2] + s54 * perp[2])),
                vec_norm((c54 * bis[0] - s54 * perp[0], c54 * bis[1] - s54 * perp[1], c54 * bis[2] - s54 * perp[2])),
            ]
        else:
            dirs = [bis]
    elif len(nbrs) == 1:
        dirs = [vec_norm((ex_xyz[0] - nbrs[0][0], ex_xyz[1] - nbrs[0][1], ex_xyz[2] - nbrs[0][2]))]
    if not dirs:
        return "", "", ""
    best = None
    for u in dirs:
        p15 = (ex_xyz[0] + 1.52 * u[0], ex_xyz[1] + 1.52 * u[1], ex_xyz[2] + 1.52 * u[2])
        p28 = (ex_xyz[0] + 2.80 * u[0], ex_xyz[1] + 2.80 * u[1], ex_xyz[2] + 2.80 * u[2])
        d15 = min((dist(p15, a[5]), f"{a[0]}:{a[1]}{a[2]}:{a[3]}") for a in prot)
        d28 = min((dist(p28, a[5]), f"{a[0]}:{a[1]}{a[2]}:{a[3]}") for a in prot)
        if best is None or d28[0] > best[1][0]:
            best = (d15, d28)
    return round(best[0][0], 2), round(best[1][0], 2), f"{best[1][1]}({best[1][0]:.2f}A)"


def main():
    summary_rows = []
    lysine_csv_rows = []
    lysine_json = {}

    for pid, res_a, method, rel_dt, desc, topo, ccd, prim_ch, part_ch, lig_ch, lig_seq, exit_nm, exit_desc in STRUCTURES:
        cif_p = download_cif(pid)
        prot, lig = parse_cif_dimer(cif_p, ccd, prim_ch, part_ch, lig_ch, lig_seq)
        assert lig, f"Ligand {ccd} ({lig_ch}:{lig_seq}) not found in {pid}"

        prim_atoms = [a for a in prot if a[0] == prim_ch]
        part_atoms = [a for a in prot if a[0] == part_ch]
        assert prim_atoms and part_atoms, f"Missing homodimer chains {prim_ch}/{part_ch} in {pid}"

        # Verify intact biological homodimer by inter-chain CA contacts < 8 A
        ca_prim = [a[5] for a in prim_atoms if a[3] == "CA"]
        ca_part = [a[5] for a in part_atoms if a[3] == "CA"]
        dimer_ca_contacts = sum(1 for x in ca_prim for y in ca_part if dist(x, y) < 8.0)
        assert dimer_ca_contacts >= 120, f"{pid} chains {prim_ch}:{part_ch} only have {dimer_ca_contacts} CA contacts (<120)"

        # Heavy-atom contact counts within 4.5 A per subunit
        prim_res_45 = {f"{a[1]}{a[2]}" for a in prim_atoms if min(dist(a[5], lx) for _, _, lx in lig) < 4.5}
        part_res_45 = {f"{a[1]}{a[2]}" for a in part_atoms if min(dist(a[5], lx) for _, _, lx in lig) < 4.5}

        # Canonical residue minimum distances across intact homodimer (min across prim/part, plus partner S280/Q277 explicit)
        res_dists = {}
        for rnum, rlbl in KEY_RES:
            ra_both = [a for a in prot if a[2] == rnum]
            res_dists[rlbl] = round(min(dist(la[2], r[5]) for la in lig for r in ra_both), 2) if ra_both else ""

        part_s280_a = [a for a in part_atoms if a[2] == 280]
        part_s280_d = round(min(dist(la[2], r[5]) for la in lig for r in part_s280_a), 2) if part_s280_a else ""
        part_min = min((dist(la[2], a[5]), f"{part_ch}:{a[1]}{a[2]}:{a[3]}") for la in lig for a in part_atoms)

        # Ordered alpha-10 regulatory loop status (271-286) on primary & partner chains
        prim_res_set = {a[2] for a in prim_atoms}
        part_res_set = {a[2] for a in part_atoms}
        miss_a10_prim = [r for r in range(271, 287) if r not in prim_res_set]
        miss_a10_part = [r for r in range(271, 287) if r not in part_res_set]
        a10_str = (
            f"{prim_ch}:{'none' if not miss_a10_prim else f'{miss_a10_prim[0]}-{miss_a10_prim[-1]}'};"
            f"{part_ch}:{'none' if not miss_a10_part else f'{miss_a10_part[0]}-{miss_a10_part[-1]}'}"
        )

        # 160-point Shrake-Rupley SASA: intact homodimer vs partner-ablated monomer vs free ligand
        dimer_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in prot] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        mono_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, _, _, _, e, x in prim_atoms] + [
            (x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig
        ]
        lig_pool = [(x, VDW.get(e, 1.70) + PROBE) for _, e, x in lig]
        n_dimer = len(prot)
        n_mono = len(prim_atoms)

        lig_sasa_dimer = {}
        lig_sasa_mono = {}
        for i, (anm, el, xyz) in enumerate(lig):
            sd = sasa_atom(xyz, el, dimer_pool, n_dimer + i)
            sm = sasa_atom(xyz, el, mono_pool, n_mono + i)
            sf = sasa_atom(xyz, el, lig_pool, i)
            lig_sasa_dimer[anm] = (sd, sf, 100.0 * sd / sf if sf > 0 else 0.0)
            lig_sasa_mono[anm] = (sm, sf, 100.0 * sm / sf if sf > 0 else 0.0)

        tot_sd = sum(v[0] for v in lig_sasa_dimer.values())
        tot_sm = sum(v[0] for v in lig_sasa_mono.values())
        tot_sf = sum(v[1] for v in lig_sasa_dimer.values())
        tot_pct_dimer = 100.0 * tot_sd / tot_sf if tot_sf else 0.0
        tot_pct_mono = 100.0 * tot_sm / tot_sf if tot_sf else 0.0

        ex_idx = [i for i, a in enumerate(lig) if a[0] == exit_nm][0]
        ex_atom = lig[ex_idx]
        ex_sd, ex_sf, ex_pct = lig_sasa_dimer[exit_nm]
        _, _, ex_pct_mono = lig_sasa_mono[exit_nm]
        delta_ex_part = round(ex_pct_mono - ex_pct, 1)
        delta_tot_part = round(tot_pct_mono - tot_pct_dimer, 1)

        # Highest-exposure ligand heavy atom (free SASA >= 5 A^2)
        top_anm, top_vals = max(
            ((k, v) for k, v in lig_sasa_dimer.items() if v[1] >= 5.0),
            key=lambda kv: kv[1][2],
        )

        # Nearest protein atom to exit atom across intact homodimer & outward vector clearance at 1.52 / 2.80 A
        near_ex = min((dist(ex_atom[2], a[5]), f"{a[0]}:{a[1]}{a[2]}:{a[3]}") for a in prot)
        vec_d15, vec_d28, vec_near28 = exit_vector_clearance(ex_atom[2], lig, prot)

        # Exposed surface lysines (SC SASA >= 40 A^2) within 30 A of exit atom across BOTH subunits of the homodimer
        lys_by = defaultdict(list)
        for idx, a in enumerate(prot):
            if a[1] == "LYS":
                lys_by[(a[0], a[2])].append((idx, a))

        lys_prim, lys_part = [], []
        for (ch, rnum), items in lys_by.items():
            nz = [a for _, a in items if a[3] == "NZ"]
            if not nz:
                continue
            dex = dist(ex_atom[2], nz[0][5])
            if dex > 30.0:
                continue
            sc_s = nz_s = 0.0
            for idx, a in items:
                if a[3] in ("N", "CA", "C", "O"):
                    continue
                area = sasa_atom(a[5], a[4], dimer_pool, idx)
                sc_s += area
                if a[3] == "NZ":
                    nz_s = area
            if sc_s >= 40.0:
                sub = "Primary" if ch == prim_ch else "Partner"
                rec = {
                    "subunit": sub,
                    "chain": ch,
                    "res_num": rnum,
                    "label": f"{sub}({ch}):K{rnum}",
                    "dist_A": round(dex, 1),
                    "sc_sasa_A2": round(sc_s, 1),
                    "nz_sasa_A2": round(nz_s, 1),
                }
                if sub == "Primary":
                    lys_prim.append(rec)
                else:
                    lys_part.append(rec)

        lys_prim.sort(key=lambda x: x["dist_A"])
        lys_part.sort(key=lambda x: x["dist_A"])
        lys_all = sorted(lys_prim + lys_part, key=lambda x: x["dist_A"])

        top3_prim = "; ".join(f"{x['chain']}:K{x['res_num']}({x['dist_A']}A,{x['sc_sasa_A2']}A2)" for x in lys_prim[:3])
        top3_part = "; ".join(f"{x['chain']}:K{x['res_num']}({x['dist_A']}A,{x['sc_sasa_A2']}A2)" for x in lys_part[:3]) if lys_part else "none"

        key_id = f"{pid}_{ccd}"
        lysine_json[key_id] = {
            "pdb_id": pid,
            "complex": desc,
            "topology": topo,
            "ligand_ccd": ccd,
            "prim_chain": prim_ch,
            "part_chain": part_ch,
            "exit_atom": exit_nm,
            "exit_sasa_dimer": round(ex_sd, 2),
            "exit_pct_exposed": round(ex_pct, 1),
            "lysines": lys_all,
        }
        for lk in lys_all:
            lysine_csv_rows.append({
                "complex_key": key_id,
                "pdb_id": pid,
                "ligand_ccd": ccd,
                "topology": topo,
                "exit_atom": exit_nm,
                "exit_pct_exposed": round(ex_pct, 1),
                "subunit": lk["subunit"],
                "chain": lk["chain"],
                "res_num": lk["res_num"],
                "label": lk["label"],
                "dist_A": lk["dist_A"],
                "sc_sasa_A2": lk["sc_sasa_A2"],
                "nz_sasa_A2": lk["nz_sasa_A2"],
            })

        print(
            f"{pid:4s}({ccd:5s}) | {topo:30s} | CA={dimer_ca_contacts:3d} res4.5({prim_ch}/{part_ch})={len(prim_res_45):2d}/{len(part_res_45):2d} | "
            f"Exit {exit_nm:3s}={ex_pct:5.1f}% (mono {ex_pct_mono:5.1f}%, dPart={delta_ex_part:+5.1f}%) | "
            f"Tot={tot_pct_dimer:4.1f}% (mono {tot_pct_mono:4.1f}%, dPart={delta_tot_part:+5.1f}%) | "
            f"S280={str(res_dists['S280_F280']):4s}A C269={str(res_dists['C269']):4s}A | nK(P/B)={len(lys_prim):2d}/{len(lys_part):2d}"
        )

        summary_rows.append({
            "pdb_id": pid,
            "resolution_A": res_a,
            "method": method,
            "release_date": rel_dt,
            "complex": desc,
            "topology_class": topo,
            "ligand_ccd": ccd,
            "prim_chain": prim_ch,
            "part_chain": part_ch,
            "dimer_ca_contacts_8A": dimer_ca_contacts,
            "prim_res_within_4p5A": len(prim_res_45),
            "part_res_within_4p5A": len(part_res_45),
            "dist_W124": res_dists["W124"],
            "dist_P127": res_dists["P127"],
            "dist_I128": res_dists["I128"],
            "dist_R132mut": res_dists["R132mut"],
            "dist_W267": res_dists["W267"],
            "dist_C269": res_dists["C269"],
            "dist_Q277": res_dists["Q277"],
            "dist_D279": res_dists["D279"],
            "dist_S280_F280": res_dists["S280_F280"],
            "dist_part_S280": part_s280_d,
            "min_dist_partner_A": round(part_min[0], 2),
            "nearest_partner_atom": part_min[1],
            "missing_alpha10_271_286": a10_str,
            "exit_atom": exit_nm,
            "exit_moiety": exit_desc,
            "exit_sasa_dimer": round(ex_sd, 2),
            "exit_sasa_free": round(ex_sf, 2),
            "exit_pct_exposed_dimer": round(ex_pct, 1),
            "exit_pct_exposed_mono": round(ex_pct_mono, 1),
            "partner_delta_exit_pct": delta_ex_part,
            "top_exposed_atom": top_anm,
            "top_exposed_pct": round(top_vals[2], 1),
            "ligand_total_sasa_dimer_pct": round(tot_pct_dimer, 1),
            "ligand_total_sasa_mono_pct": round(tot_pct_mono, 1),
            "partner_delta_total_pct": delta_tot_part,
            "nearest_protein_to_exit": f"{near_ex[1]}({near_ex[0]:.2f}A)",
            "exit_vec_min_1p52A": vec_d15,
            "exit_vec_min_2p80A": vec_d28,
            "exit_vec_nearest_2p80A": vec_near28,
            "n_lys_prim_30A": len(lys_prim),
            "n_lys_part_30A": len(lys_part),
            "top3_prim_lysines": top3_prim,
            "top3_part_lysines": top3_part,
        })

    out_csv = BASE_DIR / "idh1_pdb_sasa_summary.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    lys_csv = BASE_DIR / "idh1_pdb_lysines.csv"
    with open(lys_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(lysine_csv_rows[0].keys()))
        w.writeheader()
        w.writerows(lysine_csv_rows)

    (CACHE_DIR / "lysine_details.json").write_text(json.dumps(lysine_json, indent=2), encoding="utf-8")
    print(f"\nSaved {len(summary_rows)} rows to {out_csv} and {len(lysine_csv_rows)} lysine rows to {lys_csv}")


if __name__ == "__main__":
    main()

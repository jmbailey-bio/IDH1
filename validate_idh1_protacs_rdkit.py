"""RDKit physicochemical & CNS-MPO-aware descriptor validation, programmatic RCSB CCD exit-atom verification, and 300-DPI 2D structure rendering for clinical mutant IDH1 inhibitors and 6 PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

import pdb_idh1_structure_sasa as sasa_mod

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact RCSB CCD canonical SMILES verified live from:
#   6VEI/6ADG (9UO: vorasidenib), 6U4J (PWV: olutasidenib), 8T7O (IV3: ivosidenib), 7PJN (7SU: safusidenib/DS-1001b)
VORASIDENIB_SMI  = "C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cccc(n2)Cl"
OLUTASIDENIB_SMI = "C[C@@H](C1=Cc2cc(ccc2NC1=O)Cl)NC3=CC=C(N(C3=O)C)C#N"
IVOSIDENIB_SMI   = "c1ccc(c(c1)[C@@H](C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)[C@@H]4CCC(=O)N4c5cc(ccn5)C#N)Cl"
SAFUSIDENIB_SMI  = "Cc1cn(c2c1c(ccc2)/C=C/C(=O)O)C(=O)c3c(noc3C(C)(C)F)c4c(cc(cc4Cl)Cl)Cl"

# Compact E3 ligase recruiter building blocks (amide-capped so BasN = 0):
#  - Lenalidomide C5-piperazine (racemic glutarimide reflecting rapid in vivo epimerization; only 1 HBD)
#  - VHL VH032 hydroxyproline amide (defined (S,R,S) stereocenters; non-IMiD control for AML/CCA)
CRBN_PIP  = "N5CCN(c6ccc7c(c6)CN(C6CCC(=O)NC6=O)C7=O)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored strictly onto RCSB CCD heavy-atom IDs audited in idh1_pdb_sasa_summary.csv:
#  - Series 1: Vorasidenib (6VEI 9UO C13, 6-chloropyridin-2-yl C4; 0.0% intact homodimer / 89.4% monomer mirage)
VORA_C13_CRBN = f"C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cc(OCC(=O){CRBN_PIP})cc(n2)Cl"
VORA_C13_VHL  = f"C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cc(OC{VHL_AMIDE})cc(n2)Cl"

#  - Series 2: Olutasidenib (6U4J PWV C3, 6-chloroquinolin-2-one C8; 26.2% intact dimer, 25 homodimer lysines, lowest-MW CNS-oriented lead)
OLUTA_C3_CRBN = f"C[C@@H](C1=Cc2cc(Cl)cc(CCC(=O){CRBN_PIP})c2NC1=O)NC3=CC=C(N(C3=O)C)C#N"
OLUTA_C3_VHL  = f"C[C@@H](C1=Cc2cc(Cl)cc(CC{VHL_AMIDE})c2NC1=O)NC3=CC=C(N(C3=O)C)C#N"

#  - Series 3: Ivosidenib (8T7O IV3 C18, pyroglutamide Cbeta trans-(2S,3S); 96.3% intact homodimer, widest open portal, AML/CCA systemic series)
IVO_C18_CRBN  = f"c1ccc(c(c1)[C@@H](C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)[C@@H]4[C@H](OCC(=O){CRBN_PIP})CC(=O)N4c5cc(ccn5)C#N)Cl"
IVO_C18_VHL   = f"c1ccc(c(c1)[C@@H](C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)[C@@H]4[C@H](OC{VHL_AMIDE})CC(=O)N4c5cc(ccn5)C#N)Cl"

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, prim_ch, part_ch, lig_ch, lig_seq, expected_exit, design_note)
CANDIDATES = [
    ("Vorasidenib (Ref, 6VEI)",  VORASIDENIB_SMI,  "Ref Clinical (FDA Glioma)", "Vorasidenib (9UO)",  "None",
     None, None, None, None, None, None, None,
     "Brain-penetrant Grade 2 glioma SOC; 0.7% intact homodimer SASA (C13 entombed 0.0% vs 89.4% monomer)"),
    ("Olutasidenib (Ref, 6U4J)", OLUTASIDENIB_SMI, "Ref Clinical (FDA AML)",    "Olutasidenib (PWV)", "None",
     None, None, None, None, None, None, None,
     "Lowest-MW FDA IDH1i (354.8 Da); intrasubunit pocket with open C3 exit (26.2%) and 25 homodimer lysines"),
    ("Ivosidenib (Ref, 8T7O)",   IVOSIDENIB_SMI,   "Ref Clinical (FDA AML/CCA)","Ivosidenib (IV3)",   "None",
     None, None, None, None, None, None, None,
     "Dimer-bridging FDA IDH1i (583.0 Da); widest open solvent portal at C18 (96.3%); QTc-prolonging clinical class"),
    ("Safusidenib (Ref, 7PJN)",  SAFUSIDENIB_SMI,  "Ref Clinical (Ph2 S280F)",  "Safusidenib (7SU)",  "None",
     None, None, None, None, None, None, None,
     "Brain-penetrant S280F-active clinical scaffold (7PJN R132C/S280F); C21 exit 30.0% intact dimer"),
    ("IDH1-PROTAC-1 (Vora-CRBN)", VORA_C13_CRBN,
     "Series 1 (Dimer-Gated Control)", "Vorasidenib (6VEI C13)", "CRBN (Lenalidomide C5)",
     "6VEI", "9UO", "B", "A", "B", "502", "C13",
     "Sterically entombed C13 (0.0% intact dimer vs 89.4% monomer); negative/dissociation-trap structural control; BasN=0"),
    ("IDH1-PROTAC-2 (Vora-VHL)", VORA_C13_VHL,
     "Series 1 (Dimer-Gated Control)", "Vorasidenib (6VEI C13)", "VHL (VH032)",
     "6VEI", "9UO", "B", "A", "B", "502", "C13",
     "Sterically entombed C13 (0.0% intact dimer); high-MW lipophilic VHL non-IMiD control; BasN=0"),
    ("IDH1-PROTAC-3 (Oluta-CRBN)", OLUTA_C3_CRBN,
     "Series 2 (CNS-Oriented Lead)", "Olutasidenib (6U4J C3)", "CRBN (Lenalidomide C5)",
     "6U4J", "PWV", "A", "B", "A", "503", "C3",
     "Lowest-MW/TPSA/HBD allosteric CRBN degrader (C3 26.2%, 25 lysines); alkyl-amide linker; BasN=0; requires Kpuu/efflux testing"),
    ("IDH1-PROTAC-4 (Oluta-VHL)", OLUTA_C3_VHL,
     "Series 2 (Compact Non-IMiD)", "Olutasidenib (6U4J C3)", "VHL (VH032)",
     "6U4J", "PWV", "A", "B", "A", "503", "C3",
     "Compact non-IMiD VHL option at C3 (26.2% intact dimer); suitable for AML/CCA peripheral degradation; BasN=0"),
    ("IDH1-PROTAC-5 (Ivo-CRBN)", IVO_C18_CRBN,
     "Series 3 (AML/CCA Open-Portal)", "Ivosidenib (8T7O C18)", "CRBN (Lenalidomide C5)",
     "8T7O", "IV3", "B", "A", "A", "502", "C18",
     "Widest intact-dimer portal (C18 96.3%, 23 lysines); trans-(2S,3S)-3-oxypyroglutamide; non-BBB systemic AML/CCA focus; BasN=0"),
    ("IDH1-PROTAC-6 (Ivo-VHL)", IVO_C18_VHL,
     "Series 3 (AML/CCA Open-Portal)", "Ivosidenib (8T7O C18)", "VHL (VH032)",
     "8T7O", "IV3", "B", "A", "A", "502", "C18",
     "Widest intact-dimer portal (C18 96.3%); high-MW non-IMiD VHL systemic AML/CCA tool; BasN=0"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")


def cns_mpo_proxy(mw, clogp, tpsa, hbd, bas_n):
    """Rule-based in-silico CNS-MPO desirability proxy (0-6 scale; Wager et al. criteria with cLogP proxy for cLogD and BasN=0 proxy for pKa<=8; NOT measured BBB Kpuu)."""
    def lin(val, lo, hi):
        if val <= lo:
            return 1.0
        if val >= hi:
            return 0.0
        return (hi - val) / (hi - lo)

    s_clogp = lin(clogp, 3.0, 5.0)
    s_clogd = lin(clogp, 2.0, 4.0)  # Neutral/BasN=0 proxy
    s_mw    = lin(mw, 360.0, 500.0)
    if tpsa <= 20.0:
        s_tpsa = 0.0
    elif tpsa < 40.0:
        s_tpsa = (tpsa - 20.0) / 20.0
    elif tpsa <= 90.0:
        s_tpsa = 1.0
    elif tpsa < 120.0:
        s_tpsa = (120.0 - tpsa) / 30.0
    else:
        s_tpsa = 0.0
    s_hbd = lin(float(hbd), 0.5, 3.5)
    s_pka = 1.0 if bas_n == 0 else 0.5
    return round(s_clogp + s_clogd + s_mw + s_tpsa + s_hbd + s_pka, 2)


def in_silico_physchem_tier(mw, clogp, tpsa, hbd, series, e3_ligase):
    if "Ref" in series:
        if mw <= 450 and tpsa <= 105:
            return "Ro5 Brain-Oriented Clinical Reference"
        return "Borderline/Large Clinical Reference"
    if "Dimer-Gated" in series:
        return "Sterically Entombed Control (0.0% Dimer SASA)"
    if mw <= 760 and tpsa <= 185 and hbd <= 3 and clogp <= 4.5:
        return "Compact bRo5 CRBN Lead (BasN=0; CNS-Challenged)"
    if mw <= 860 and "VHL" in e3_ligase:
        return "Compact bRo5 Non-IMiD VHL Design (Peripheral)"
    if "CRBN" in e3_ligase:
        return "High-MW Open-Portal CRBN Design (Non-BBB)"
    return "High-MW Open-Portal VHL Design (Non-BBB)"


def cif_ligand_graph(pid: str, ccd: str, prim_ch: str, part_ch: str, lig_ch: str, lig_seq: str):
    """Build an RDKit heavy-atom connectivity graph from the PDB mmCIF ligand with exact CCD atom names."""
    cif_p = BASE_DIR / ".cache" / "pdb" / f"{pid}.cif"
    _, lig = sasa_mod.parse_cif_dimer(cif_p, ccd, prim_ch, part_ch, lig_ch, lig_seq)
    rw = Chem.RWMol()
    for anm, el, _ in lig:
        atom = Chem.Atom(el.capitalize())
        atom.SetProp("ccd_name", anm)
        rw.AddAtom(atom)
    for i in range(len(lig)):
        for j in range(i + 1, len(lig)):
            d = sasa_mod.dist(lig[i][2], lig[j][2])
            max_b = 1.95 if (lig[i][1] in ("S", "CL", "BR") or lig[j][1] in ("S", "CL", "BR")) else 1.70
            if d < max_b:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    return rw.GetMol()


def verify_protac_exit_atom(mol, pid: str, ccd: str, prim_ch: str, part_ch: str, lig_ch: str, lig_seq: str, expected_exit: str) -> str:
    """Assert that the PROTAC linker attaches strictly at the exact CCD exit atom reported in idh1_pdb_sasa_summary.csv."""
    ref_g = cif_ligand_graph(pid, ccd, prim_ch, part_ch, lig_ch, lig_seq)
    pmol_single = Chem.RWMol(mol)
    for b in pmol_single.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in pmol_single.GetAtoms():
        a.SetIsAromatic(False)
    pmol_single = pmol_single.GetMol()

    matches = pmol_single.GetSubstructMatches(ref_g)
    assert matches, f"CCD heavy-atom graph for {pid}/{ccd} not embedded in PROTAC"
    best_attached = None
    for match in matches:
        mset = set(match)
        attached = set()
        for ref_i, p_i in enumerate(match):
            for nb in pmol_single.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    attached.add(ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name"))
        if best_attached is None or len(attached) < len(best_attached):
            best_attached = attached
    assert best_attached == {expected_exit}, (
        f"Exit-atom mismatch for {pid}/{ccd}: PROTAC attaches at {best_attached}, expected {{{expected_exit}}}"
    )
    return next(iter(best_attached))


def load_unicode_bold_font(size: int):
    for fp in (
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/Library/Fonts/Arial Unicode.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ):
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                continue
    return ImageFont.load_default()


def main():
    sasa_exit_map = {}
    with open(BASE_DIR / "idh1_pdb_sasa_summary.csv") as f:
        for r in csv.DictReader(f):
            sasa_exit_map[(r["pdb_id"], r["ligand_ccd"])] = (r["exit_atom"], float(r["exit_pct_exposed_dimer"]))

    core_vora  = Chem.MolFromSmiles("CC(C(F)(F)F)Nc1nc(nc(n1)NC(C)C(F)(F)F)c2cccc(n2)Cl")
    core_oluta = Chem.MolFromSmiles("CC(C1=Cc2cc(ccc2NC1=O)Cl)NC3=CC=C(N(C3=O)C)C#N")
    core_ivo   = Chem.MolFromSmiles("c1ccc(c(c1)C(C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)C4CCC(=O)N4c5cc(ccn5)C#N)Cl")
    core_crbn  = Chem.MolFromSmiles("O=C1CCC(N2Cc3cc(N4CCNCC4)ccc3C2=O)C(=O)N1")
    core_vhl   = Chem.MolFromSmiles("CC(C)(C)C(NC=O)C(=O)N1CC(O)CC1C(=O)NCc1ccc(-c2scnc2C)cc1")

    rows, mols, legends = [], [], []
    print(f"{'Candidate':28s} | {'Exit':4s} | {'Formula':19s} | {'MW':7s} | {'cLogP':5s} | {'TPSA':5s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s} | {'MPO*':4s} | {'In-Silico Profile'}")
    for name, smi, ser, wh, e3, ref_pdb, ref_ccd, p_ch, b_ch, l_ch, l_sq, exp_exit, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"INVALID SMILES for {name}: {smi}"
        if "Vora-" in name:
            assert mol.HasSubstructMatch(core_vora), f"Vorasidenib core mismatch in {name}"
        elif "Oluta-" in name:
            assert mol.HasSubstructMatch(core_oluta), f"Olutasidenib core mismatch in {name}"
        elif "Ivo-" in name:
            assert mol.HasSubstructMatch(core_ivo), f"Ivosidenib core mismatch in {name}"
        if "CRBN" in e3:
            assert mol.HasSubstructMatch(core_crbn), f"CRBN core mismatch in {name}"
        elif "VHL" in e3:
            assert mol.HasSubstructMatch(core_vhl), f"VHL core mismatch in {name}"

        verified_exit = "Ref"
        verified_sasa_pct = ""
        if ref_pdb is not None:
            csv_exit, csv_pct = sasa_exit_map[(ref_pdb, ref_ccd)]
            assert csv_exit == exp_exit, f"CSV exit atom {csv_exit} != expected {exp_exit} for {ref_pdb}/{ref_ccd}"
            verified_exit = verify_protac_exit_atom(mol, ref_pdb, ref_ccd, p_ch, b_ch, l_ch, l_sq, csv_exit)
            verified_sasa_pct = csv_pct

        can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        form = rdMolDescriptors.CalcMolFormula(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        lp = round(Crippen.MolLogP(mol), 2)
        tp = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        mpo = cns_mpo_proxy(mw, lp, tp, hbd, bas_n)
        tier = in_silico_physchem_tier(mw, lp, tp, hbd, ser, e3)

        print(f"{name:28s} | {verified_exit:4s} | {form:19s} | {mw:7.2f} | {lp:5.2f} | {tp:5.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d} | {mpo:4.2f} | {tier}")
        rows.append({
            "candidate": name,
            "series": ser,
            "warhead": wh,
            "e3_ligase": e3,
            "verified_ccd_exit_atom": verified_exit,
            "verified_exit_sasa_dimer_pct": verified_sasa_pct,
            "canonical_smiles": can,
            "formula": form,
            "mw": mw,
            "clogp": lp,
            "tpsa": tp,
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "cns_mpo_proxy": mpo,
            "in_silico_physchem_tier": tier,
            "design_note": note,
        })
        mols.append(mol)
        legends.append(f"{name}\nMW {mw:.0f} | TPSA {tp:.0f} | cLogP {lp:.2f} | HBD {hbd} | BasN {bas_n}")

    out_csv = BASE_DIR / "idh1_protac_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    fig4_p = FIG_DIR / "Figure4_IDH1_PROTAC_2D_Structures.png"
    for idx_m, m in enumerate(mols):
        if idx_m == len(mols) - 1:
            # Untangled classic 2D depiction prevents ring/linker overlap on 1070 Da IDH1-PROTAC-6
            rdDepictor.SetPreferCoordGen(False)
            rdDepictor.Compute2DCoords(m)
            rdDepictor.SetPreferCoordGen(True)
        else:
            try:
                rdCoordGen.AddCoords(m)
            except Exception:
                rdDepictor.Compute2DCoords(m)

    dopts_a = Draw.MolDrawOptions()
    dopts_a.bondLineWidth = 2.0
    dopts_a.legendFontSize = 15
    dopts_a.legendFraction = 0.24
    dopts_a.padding = 0.08
    img_a = Draw.MolsToGridImage(
        mols[:4], molsPerRow=4, subImgSize=(520, 390),
        legends=legends[:4], drawOptions=dopts_a, returnPNG=False,
    )

    dopts_b = Draw.MolDrawOptions()
    dopts_b.bondLineWidth = 2.0
    dopts_b.legendFontSize = 17
    dopts_b.legendFraction = 0.22
    dopts_b.padding = 0.08
    img_b = Draw.MolsToGridImage(
        mols[4:], molsPerRow=2, subImgSize=(1040, 390),
        legends=legends[4:], drawOptions=dopts_b, returnPNG=False,
    )

    banner_h = 52
    gap = 18
    W = max(img_a.width, img_b.width)
    H = banner_h + img_a.height + gap + banner_h + img_b.height + 16
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    font_hdr = load_unicode_bold_font(24)

    draw.rectangle([10, 6, W - 10, banner_h - 4], fill=(241, 245, 249), outline=(203, 213, 225), width=2)
    draw.text((26, 14), "A. RCSB CCD-Verified Clinical Mutant-IDH1 Inhibitors (Dimer-Interface & Intrasubunit Allosteric)", fill=(15, 23, 42), font=font_hdr)
    canvas.paste(img_a, (0, banner_h))

    y_b = banner_h + img_a.height + gap
    draw.rectangle([10, y_b, W - 10, y_b + banner_h - 10], fill=(239, 246, 255), outline=(147, 197, 253), width=2)
    draw.text((26, y_b + 8), "B. RDKit-Validated Mutant-IDH1 PROTACs (Series 1: Vorasidenib C13 | Series 2: Olutasidenib C3 | Series 3: Ivosidenib C18)", fill=(30, 58, 138), font=font_hdr)
    canvas.paste(img_b, (0, y_b + banner_h - 4))

    canvas.save(str(fig4_p), dpi=(300, 300))
    print(f"\nSaved: {out_csv}")
    print(f"Saved: {fig4_p} ({fig4_p.stat().st_size // 1024} KB, {canvas.width}x{canvas.height})")


if __name__ == "__main__":
    main()

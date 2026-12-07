"""RDKit physicochemical & CNS-MPO-aware descriptor validation, offline RCSB CCD exit-atom & CIP stereochemistry verification, and uniformly scaled 300-DPI 2D structure rendering for clinical mutant IDH1 inhibitors and 6 PROTACs."""

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact RCSB CCD canonical SMILES verified live from:
#   6VEI/6ADG (9UO: vorasidenib), 6U4J (PWV: olutasidenib), 8T7O (IV3: ivosidenib), 7PJN (7SU: safusidenib/DS-1001b)
VORASIDENIB_SMI  = "C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cccc(n2)Cl"
OLUTASIDENIB_SMI = "C[C@@H](C1=Cc2cc(ccc2NC1=O)Cl)NC3=CC=C(N(C3=O)C)C#N"
IVOSIDENIB_SMI   = "c1ccc(c(c1)[C@@H](C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)[C@@H]4CCC(=O)N4c5cc(ccn5)C#N)Cl"
SAFUSIDENIB_SMI  = "Cc1cn(c2c1c(ccc2)/C=C/C(=O)O)C(=O)c3c(noc3C(C)(C)F)c4c(cc(cc4Cl)Cl)Cl"

# Official RCSB CCD heavy-atom connectivity graphs (exact CCD atom IDs & bond graphs verified against
# 6VEI/9UO, 6U4J/PWV, and 8T7O/IV3) so exit-atom verification works cleanly on a fresh git checkout
# without requiring ignored .cache/pdb/<PDB>.cif downloads.
CCD_HEAVY_GRAPHS = {
    "9UO": {
        "ref_smiles": VORASIDENIB_SMI,
        "atoms": [
            ("C10", "C"), ("C13", "C"), ("C15", "C"), ("C21", "C"), ("C22", "C"),
            ("C01", "C"), ("C02", "C"), ("C03", "C"), ("C08", "C"), ("C11", "C"),
            ("C12", "C"), ("C14", "C"), ("C19", "C"), ("C23", "C"), ("F04", "F"),
            ("F05", "F"), ("F06", "F"), ("F24", "F"), ("F25", "F"), ("F26", "F"),
            ("N07", "N"), ("N09", "N"), ("N17", "N"), ("N18", "N"), ("N20", "N"),
            ("N27", "N"), ("CL1", "Cl"),
        ],
        "bonds": [
            (0, 9), (0, 21), (0, 23), (1, 10), (1, 11), (2, 11), (2, 22), (2, 26),
            (3, 4), (3, 13), (3, 24), (5, 6), (6, 7), (6, 20), (7, 14), (7, 15),
            (7, 16), (8, 20), (8, 21), (8, 25), (9, 10), (9, 22), (12, 23), (12, 24),
            (12, 25), (13, 17), (13, 18), (13, 19),
        ],
    },
    "PWV": {
        "ref_smiles": OLUTASIDENIB_SMI,
        "atoms": [
            ("O1", "O"), ("C1", "C"), ("N1", "N"), ("C2", "C"), ("C3", "C"),
            ("C4", "C"), ("C5", "C"), ("CL1", "Cl"), ("C6", "C"), ("C7", "C"),
            ("C8", "C"), ("C9", "C"), ("C10", "C"), ("C11", "C"), ("N2", "N"),
            ("C12", "C"), ("C13", "C"), ("C14", "C"), ("C15", "C"), ("C16", "C"),
            ("N3", "N"), ("N4", "N"), ("C17", "C"), ("C18", "C"), ("O2", "O"),
        ],
        "bonds": [
            (0, 1), (1, 2), (1, 11), (2, 3), (3, 4), (3, 9), (4, 5), (5, 6),
            (6, 7), (6, 8), (8, 9), (9, 10), (10, 11), (11, 12), (12, 13), (12, 14),
            (14, 15), (15, 16), (15, 23), (16, 17), (17, 18), (18, 19), (18, 21),
            (19, 20), (21, 22), (21, 23), (23, 24),
        ],
    },
    "IV3": {
        "ref_smiles": IVOSIDENIB_SMI,
        "atoms": [
            ("N1", "N"), ("N3", "N"), ("C4", "C"), ("C5", "C"), ("C6", "C"),
            ("C7", "C"), ("C8", "C"), ("C10", "C"), ("C13", "C"), ("C15", "C"),
            ("C17", "C"), ("C20", "C"), ("C21", "C"), ("C22", "C"), ("C24", "C"),
            ("C26", "C"), ("N5", "N"), ("C25", "C"), ("C23", "C"), ("N4", "N"),
            ("O2", "O"), ("C19", "C"), ("C18", "C"), ("C16", "C"), ("O1", "O"),
            ("C11", "C"), ("C14", "C"), ("F2", "F"), ("N2", "N"), ("C12", "C"),
            ("C3", "C"), ("O", "O"), ("N", "N"), ("C2", "C"), ("C1", "C"),
            ("C27", "C"), ("C", "C"), ("F1", "F"), ("F", "F"), ("CL", "Cl"), ("C9", "C"),
        ],
        "bonds": [
            (0, 2), (0, 23), (0, 25), (1, 10), (1, 11), (1, 12), (2, 3), (2, 30),
            (3, 4), (3, 7), (4, 5), (5, 6), (6, 40), (7, 39), (7, 40), (8, 26),
            (8, 28), (9, 25), (9, 26), (10, 22), (10, 23), (11, 20), (11, 21),
            (12, 15), (12, 19), (13, 18), (13, 19), (14, 15), (14, 17), (14, 18),
            (16, 17), (21, 22), (23, 24), (25, 29), (26, 27), (28, 29), (30, 31),
            (30, 32), (32, 33), (33, 34), (33, 35), (34, 36), (35, 36), (36, 37), (36, 38),
        ],
    },
}

# Compact E3 ligase recruiter building blocks (amide-capped so BasN = 0):
#  - Lenalidomide C5-piperazine (racemic glutarimide reflecting rapid in vivo epimerization; only 1 HBD)
#  - VHL VH032 hydroxyproline amide (defined (S,R,S) stereocenters; non-IMiD control for AML/CCA)
CRBN_PIP  = "N5CCN(c6ccc7c(c6)CN(C6CCC(=O)NC6=O)C7=O)CC5"
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"

# Anchored strictly onto RCSB CCD heavy-atom IDs audited in idh1_pdb_sasa_summary.csv:
#  - Series 1: Vorasidenib (6VEI 9UO C13, 6-chloropyridin-2-yl C4; 0.0% intact homodimer / 89.4% monomer mirage)
VORA_C13_CRBN = f"C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cc(OCC(=O){CRBN_PIP})cc(n2)Cl"
VORA_C13_VHL  = f"C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cc(OC{VHL_AMIDE})cc(n2)Cl"

#  - Series 2: Olutasidenib (6U4J PWV C3, 6-chloroquinolin-2-one C8; 26.2% SASA, 25 lysines; A:ASP279 2.51-2.78A clash along rigid C3 axis)
OLUTA_C3_CRBN = f"C[C@@H](C1=Cc2cc(Cl)cc(CCC(=O){CRBN_PIP})c2NC1=O)NC3=CC=C(N(C3=O)C)C#N"
OLUTA_C3_VHL  = f"C[C@@H](C1=Cc2cc(Cl)cc(CC{VHL_AMIDE})c2NC1=O)NC3=CC=C(N(C3=O)C)C#N"

#  - Series 3: Ivosidenib (8T7O IV3 C18, pyroglutamide Cbeta exact trans-(2S,3S); 96.3% intact homodimer, >4.3A clearance, AML/CCA systemic series)
IVO_C18_CRBN  = f"c1ccc(c(c1)[C@@H](C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)[C@@H]4[C@@H](OCC(=O){CRBN_PIP})CC(=O)N4c5cc(ccn5)C#N)Cl"
IVO_C18_VHL   = f"c1ccc(c(c1)[C@@H](C(=O)NC2CC(C2)(F)F)N(c3cc(cnc3)F)C(=O)[C@@H]4[C@@H](OC{VHL_AMIDE})CC(=O)N4c5cc(ccn5)C#N)Cl"

# Tuple: (name, smiles, series, warhead, e3_ligase, ref_pdb, ref_ccd, expected_exit, design_note)
CANDIDATES = [
    ("Vorasidenib (Ref, 6VEI)",  VORASIDENIB_SMI,  "Ref Clinical (FDA Glioma)", "Vorasidenib (9UO)",  "None",
     None, None, None,
     "Brain-penetrant Grade 2 glioma SOC; 0.7% intact homodimer SASA (C13 entombed 0.0% vs 89.4% monomer)"),
    ("Olutasidenib (Ref, 6U4J)", OLUTASIDENIB_SMI, "Ref Clinical (FDA AML)",    "Olutasidenib (PWV)", "None",
     None, None, None,
     "Lowest-MW FDA IDH1i (354.8 Da; clinical glioma CSF/BBB penetration); C3 26.2% SASA but 2.51-2.78A A:ASP279 vector clash"),
    ("Ivosidenib (Ref, 8T7O)",   IVOSIDENIB_SMI,   "Ref Clinical (FDA AML/CCA)","Ivosidenib (IV3)",   "None",
     None, None, None,
     "Dimer-bridging FDA IDH1i (583.0 Da); widest unobstructed solvent portal at C18 (96.3%, >4.3A clearance); QTc-prolonging class"),
    ("Safusidenib (Ref, 7PJN)",  SAFUSIDENIB_SMI,  "Ref Clinical (Ph2 S280F)",  "Safusidenib (7SU)",  "None",
     None, None, None,
     "Brain-penetrant S280F-active scaffold (7PJN R132C/S280F); unobstructed C21 exit (30.0%, >3.9A clearance)"),
    ("IDH1-PROTAC-1 (Vora-CRBN)", VORA_C13_CRBN,
     "Series 1 (Dimer-Gated Control)", "Vorasidenib (6VEI C13)", "CRBN (Lenalidomide C5)",
     "6VEI", "9UO", "C13",
     "Sterically entombed C13 (0.0% intact dimer vs 89.4% monomer; 1.41A A:ASP273 clash); negative/dissociation-trap control; BasN=0"),
    ("IDH1-PROTAC-2 (Vora-VHL)", VORA_C13_VHL,
     "Series 1 (Dimer-Gated Control)", "Vorasidenib (6VEI C13)", "VHL (VH032)",
     "6VEI", "9UO", "C13",
     "Sterically entombed C13 (0.0% intact dimer); high-MW lipophilic VHL non-IMiD control; BasN=0"),
    ("IDH1-PROTAC-3 (Oluta-CRBN)", OLUTA_C3_CRBN,
     "Series 2 (Compact Allosteric)", "Olutasidenib (6U4J C3)", "CRBN (Lenalidomide C5)",
     "6U4J", "PWV", "C3",
     "Lowest-MW/TPSA/HBD CRBN benchmark (25 lysines); 6U4J C3 faces 2.51-2.78A A:ASP279 clash requiring alpha10 remodeling; exceeds intact Grade 2 glioma BBB; BasN=0"),
    ("IDH1-PROTAC-4 (Oluta-VHL)", OLUTA_C3_VHL,
     "Series 2 (Compact Non-IMiD)", "Olutasidenib (6U4J C3)", "VHL (VH032)",
     "6U4J", "PWV", "C3",
     "Compact non-IMiD VHL option at C3 (A:ASP279 clash/remodeling); peripheral AML/CCA degradation benchmark; BasN=0"),
    ("IDH1-PROTAC-5 (Ivo-CRBN)", IVO_C18_CRBN,
     "Series 3 (AML/CCA Open-Portal)", "Ivosidenib (8T7O C18)", "CRBN (Lenalidomide C5)",
     "8T7O", "IV3", "C18",
     "Widest unobstructed intact-dimer portal (C18 96.3%, >4.3A clearance, 23 lysines); exact trans-(2S,3S)-3-oxypyroglutamide; non-BBB systemic AML/CCA focus; BasN=0"),
    ("IDH1-PROTAC-6 (Ivo-VHL)", IVO_C18_VHL,
     "Series 3 (AML/CCA Open-Portal)", "Ivosidenib (8T7O C18)", "VHL (VH032)",
     "8T7O", "IV3", "C18",
     "Widest unobstructed intact-dimer portal (C18 96.3%, >4.3A clearance); exact trans-(2S,3S)-3-oxypyroglutamide; non-IMiD VHL systemic AML/CCA tool; BasN=0"),
]

# Rule-based aliphatic basic-amine filter (sp3 N excluding amides, sulfonamides, aryl-bound N, imides, ureas)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")
PYROGLUTAMIDE_SMARTS = Chem.MolFromSmarts("[C;R]1(C(=O)N)[C;R](O)[CH2;R][C;R](=O)[N;R]1")
VHL_VH032_SMARTS = Chem.MolFromSmarts("O=C(N[C;H1](C(C)(C)C)C(=O)N1C[C;H1](O)C[C;H1]1C(=O)NCc2ccc(-c3scnc3C)cc2)")


def cns_mpo_proxy(mw, clogp, tpsa, hbd, bas_n):
    """Rule-based in-silico CNS-MPO desirability proxy (0-6 scale; Wager et al. criteria with cLogP proxy for cLogD and BasN=0 proxy for pKa<=8).
    CAVEAT: Wager CNS-MPO clips MW >= 500 Da and TPSA >= 120 A^2 at 0.0 with no further penalty, so 737-967 Da bRo5 PROTACs retain ~2.5-2.7 points from cLogP/HBD/BasN=0 even though passive transit across an intact Grade 2 glioma BBB is implausible."""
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
        return "Compact bRo5 CRBN Benchmark (Intact-BBB Limited)"
    if mw <= 860 and "VHL" in e3_ligase:
        return "Compact bRo5 Non-IMiD VHL Design (Peripheral)"
    if "CRBN" in e3_ligase:
        return "High-MW Open-Portal CRBN Design (Non-BBB)"
    return "High-MW Open-Portal VHL Design (Non-BBB)"


def to_single_bond_graph(mol):
    g = Chem.RWMol(mol)
    for b in g.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    for a in g.GetAtoms():
        a.SetIsAromatic(False)
    return g.GetMol()


def ccd_ligand_graph(ccd: str):
    """Construct the official RCSB CCD heavy-atom graph with exact CCD atom names and self-verify isomorphism against the canonical CCD SMILES."""
    spec = CCD_HEAVY_GRAPHS[ccd]
    rw = Chem.RWMol()
    for anm, el in spec["atoms"]:
        atom = Chem.Atom(el)
        atom.SetProp("ccd_name", anm)
        rw.AddAtom(atom)
    for i, j in spec["bonds"]:
        rw.AddBond(i, j, Chem.BondType.SINGLE)
    g = rw.GetMol()
    ref_single = to_single_bond_graph(Chem.MolFromSmiles(spec["ref_smiles"]))
    assert ref_single.GetNumAtoms() == g.GetNumAtoms() and ref_single.HasSubstructMatch(g), (
        f"Embedded CCD graph for {ccd} failed isomorphism self-check against official CCD SMILES"
    )
    return g


def verify_protac_exit_atom(mol, pid: str, ccd: str, expected_exit: str) -> str:
    """Assert that the PROTAC linker attaches strictly at the exact CCD exit atom reported in idh1_pdb_sasa_summary.csv."""
    ref_g = ccd_ligand_graph(ccd)
    pmol_single = to_single_bond_graph(mol)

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


def assert_stereochemistry(name: str, mol):
    """Explicit RDKit CIP stereochemistry assertions across all reference clinical warheads and PROTACs."""
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    cips = [c for _, c in centers]
    if name.startswith("Vorasidenib"):
        assert cips == ["R", "R"], f"Expected Vorasidenib (R,R), got {centers}"
    elif name.startswith("Olutasidenib"):
        assert cips == ["S"], f"Expected Olutasidenib (S), got {centers}"
    elif name.startswith("Ivosidenib"):
        assert cips == ["S", "S"], f"Expected Ivosidenib (2S,2'S), got {centers}"
    elif "Ivo-" in name:
        match = mol.GetSubstructMatch(PYROGLUTAMIDE_SMARTS)
        assert match, f"Substituted pyroglutamide motif missing in {name}"
        c2_cip = mol.GetAtomWithIdx(match[0]).GetProp("_CIPCode")
        c3_cip = mol.GetAtomWithIdx(match[4]).GetProp("_CIPCode")
        assert (c2_cip, c3_cip) == ("S", "S"), (
            f"Series 3 stereochemistry error in {name}: expected trans-(2S,3S), got (2{c2_cip},3{c3_cip})"
        )
    if "CRBN" in name:
        assert cips.count("?") == 1, f"Expected exactly 1 racemic glutarimide stereocenter in {name}, got {centers}"
    elif "VHL" in name:
        assert "?" not in cips, f"Unexpected unassigned stereocenter in VHL PROTAC {name}: {centers}"
        vhl_match = mol.GetSubstructMatch(VHL_VH032_SMARTS)
        assert vhl_match, f"VH032 motif missing in VHL PROTAC {name}"
        tleu_cip = mol.GetAtomWithIdx(vhl_match[3]).GetProp("_CIPCode")
        hyp4_cip = mol.GetAtomWithIdx(vhl_match[12]).GetProp("_CIPCode")
        hyp2_cip = mol.GetAtomWithIdx(vhl_match[15]).GetProp("_CIPCode")
        assert (tleu_cip, hyp4_cip, hyp2_cip) == ("S", "R", "S"), (
            f"VHL VH032 stereochemistry error in {name}: expected (S,R,S), got ({tleu_cip},{hyp4_cip},{hyp2_cip})"
        )


def verify_vhl_stereochemistry_assertion():
    """Inline negative unit test: inverting the VH032 hydroxyproline C4-OH center MUST raise AssertionError."""
    assert "[C@H](O)" in VHL_AMIDE, "Expected (4R)-hydroxyproline token in VHL_AMIDE"
    inverted_vhl = VHL_AMIDE.replace("[C@H](O)", "[C@@H](O)", 1)
    inverted_smi = f"C[C@H](C(F)(F)F)Nc1nc(nc(n1)N[C@H](C)C(F)(F)F)c2cc(OC{inverted_vhl})cc(n2)Cl"
    inv_mol = Chem.MolFromSmiles(inverted_smi)
    assert inv_mol is not None
    raised = False
    try:
        assert_stereochemistry("IDH1-PROTAC-2-InvertedHyp (Vora-VHL)", inv_mol)
    except AssertionError as exc:
        assert "expected (S,R,S), got (S,S,S)" in str(exc), f"Unexpected AssertionError: {exc}"
        raised = True
    assert raised, "VHL stereochemistry assertion failed to reject inverted hydroxyproline (S,S,S) diastereomer"
    print("[PASS] VHL (S,R,S) stereochemistry assertion unit test verified (inverted Hyp C4-OH -> AssertionError).")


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


def normalize_2d_coords(mol, target_bond_len: float = 1.5):
    """Generate clean 2D coordinates and rescale uniformly to target_bond_len so all grid tiles render at identical scale."""
    try:
        rdCoordGen.AddCoords(mol)
    except Exception:
        rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    blens = []
    for b in mol.GetBonds():
        p1 = conf.GetAtomPosition(b.GetBeginAtomIdx())
        p2 = conf.GetAtomPosition(b.GetEndAtomIdx())
        blens.append((p1 - p2).Length())
    if blens:
        avg_len = sum(blens) / len(blens)
        if avg_len > 1e-4:
            scale = target_bond_len / avg_len
            for i in range(mol.GetNumAtoms()):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, (p.x * scale, p.y * scale, 0.0))


def main():
    verify_vhl_stereochemistry_assertion()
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
    for name, smi, ser, wh, e3, ref_pdb, ref_ccd, exp_exit, note in CANDIDATES:
        mol_raw = Chem.MolFromSmiles(smi)
        assert mol_raw is not None, f"INVALID SMILES for {name}: {smi}"
        # Canonicalize and re-parse BEFORE descriptor calculation so CSV/Table 4 numbers match canonical_smiles 100%
        can = Chem.MolToSmiles(mol_raw, isomericSmiles=True, canonical=True)
        mol = Chem.MolFromSmiles(can)
        assert mol is not None, f"INVALID canonical SMILES for {name}: {can}"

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

        assert_stereochemistry(name, mol)

        verified_exit = "Ref"
        verified_sasa_pct = ""
        if ref_pdb is not None:
            csv_exit, csv_pct = sasa_exit_map[(ref_pdb, ref_ccd)]
            assert csv_exit == exp_exit, f"CSV exit atom {csv_exit} != expected {exp_exit} for {ref_pdb}/{ref_ccd}"
            verified_exit = verify_protac_exit_atom(mol, ref_pdb, ref_ccd, csv_exit)
            verified_sasa_pct = csv_pct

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
            "verified_exit_sasa_dimer_pct": f"{verified_sasa_pct:.1f}" if verified_sasa_pct != "" else "",
            "canonical_smiles": can,
            "formula": form,
            "mw": f"{mw:.2f}",
            "clogp": f"{lp:.2f}",
            "tpsa": f"{tp:.1f}",
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "basic_amines": bas_n,
            "cns_mpo_proxy": f"{mpo:.2f}",
            "in_silico_physchem_tier": tier,
            "design_note": note,
        })
        mols.append((mol, mol_raw))
        legends.append(f"{name}\nMW {mw:.1f} | TPSA {tp:.1f} | cLogP {lp:.2f} | HBD {hbd} | BasN {bas_n}")

    out_csv = BASE_DIR / "idh1_protac_candidates.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    fig4_p = FIG_DIR / "Figure4_IDH1_PROTAC_2D_Structures.png"
    draw_mols = []
    for idx_m, (m_can, m_raw) in enumerate(mols):
        if idx_m == len(mols) - 1:
            # Untangled classic 2D depiction on raw atom order avoids ring/linker crossing on 1070 Da IDH1-PROTAC-6,
            # rescaled identically to 1.5 A bond length so all 6 Panel B tiles match scale verbatim.
            rdDepictor.SetPreferCoordGen(False)
            rdDepictor.Compute2DCoords(m_raw)
            rdDepictor.SetPreferCoordGen(True)
            conf = m_raw.GetConformer()
            blens = [(conf.GetAtomPosition(b.GetBeginAtomIdx()) - conf.GetAtomPosition(b.GetEndAtomIdx())).Length() for b in m_raw.GetBonds()]
            scale = 1.5 / (sum(blens) / len(blens))
            for i in range(m_raw.GetNumAtoms()):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, (p.x * scale, p.y * scale, 0.0))
            draw_mols.append(m_raw)
        else:
            normalize_2d_coords(m_can, target_bond_len=1.5)
            draw_mols.append(m_can)

    dopts_a = Draw.MolDrawOptions()
    dopts_a.bondLineWidth = 2.0
    dopts_a.fixedBondLength = 28.0
    dopts_a.legendFontSize = 15
    dopts_a.legendFraction = 0.24
    dopts_a.padding = 0.06
    img_a = Draw.MolsToGridImage(
        draw_mols[:4], molsPerRow=4, subImgSize=(520, 390),
        legends=legends[:4], drawOptions=dopts_a, returnPNG=False,
    )

    dopts_b = Draw.MolDrawOptions()
    dopts_b.bondLineWidth = 2.0
    dopts_b.fixedBondLength = 25.0
    dopts_b.legendFontSize = 17
    dopts_b.legendFraction = 0.20
    dopts_b.padding = 0.06
    img_b = Draw.MolsToGridImage(
        draw_mols[4:], molsPerRow=2, subImgSize=(1040, 390),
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

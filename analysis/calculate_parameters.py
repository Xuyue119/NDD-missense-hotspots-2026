#!/usr/bin/env python3
"""Compute the 27 Table S13 features for single-chain ColabFold models."""

import argparse
import math
import re
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from scipy.spatial import KDTree
from scipy.spatial.distance import cdist
from pymol import cmd

FEATURES = [
    "Avg_pLDDT_diff",
    "Buried_to_exposed",
    "Contacts_relative_change",
    "Displacement_at_site",
    "Displacement_neighborhood_max",
    "dRSA",
    "HBond_change_at_site",
    "HBond_Energy_avg_diff",
    "HBonds_geometric_density_diff",
    "Hydrophobic_SASA_density_diff",
    "Large_Dihedral_prop",
    "Local_Strain_neigh_norm",
    "Local_Strain_site_norm",
    "Max_ca_norm_Rg",
    "MutSite_pLDDT_diff",
    "Phi_avg_diff",
    "Phi_avg_diff_at_site",
    "Phi_avg_diff_neighborhood",
    "pLDDT_drop_count_norm",
    "Psi_avg_diff",
    "Psi_avg_diff_at_site",
    "Psi_avg_diff_neighborhood",
    "RMSD_local_norm_Rg",
    "RMSD_norm_Rg",
    "RMSD_within_15A_of_site",
    "Salt_Bridges_density_diff",
    "Total_SASA_density_diff",
]
PLDDT_THRESHOLD = 70.0
PLDDT_DROP_THRESHOLD = 10.0
RSA_BURIED_THRESHOLD = 0.25

HYDROPHOBIC = set(["A", "V", "I", "L", "M", "F", "W", "P", "G"])
POSITIVE_AA = set(["R", "K", "H"])
NEGATIVE_AA = set(["D", "E"])
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
MAX_ASA = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "Q": 225,
    "E": 223,
    "G": 104,
    "H": 224,
    "I": 197,
    "L": 201,
    "K": 236,
    "M": 224,
    "F": 228,
    "P": 159,
    "S": 155,
    "T": 172,
    "W": 285,
    "Y": 263,
    "V": 174,
}


def angular_diff_deg(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    d = np.abs(a - b) % 360.0
    return np.where(d > 180.0, 360.0 - d, d)


def kabsch_superposition(P, Q):
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    P_c = P.mean(0)
    Q_c = Q.mean(0)
    Pc = P - P_c
    Qc = Q - Q_c
    H = Qc.T @ Pc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = P_c - R @ Q_c
    return R, t


def safe_div(a, b, eps=1e-6):
    if a is None or b is None:
        return np.nan
    try:
        if pd.isna(a) or pd.isna(b):
            return np.nan
    except (TypeError, ValueError):
        return np.nan
    return a / (b + eps)


HB_PATTERN = re.compile(r"(-?\d+),\s*(-?\d+\.\d+)")
INT_PATTERN = re.compile(r"\d+")


def parse_dssp(file_path):
    rows = []
    started = False
    with open(file_path) as f:
        for line in f:
            if line.startswith("  #  RESIDUE"):
                started = True
                continue
            if not (started and line.strip()):
                continue
            line = line.rstrip("\n")
            if len(line) < 30:
                continue
            try:
                res_id = int(line[0:5].strip())
            except (ValueError, IndexError):
                continue

            chain = line[11] if len(line) > 11 else " "
            aa = line[13] if len(line) > 13 else "X"
            acc = 0
            acc_end_pos = 38
            if len(line) >= 39:
                acc_str = line[34:39].strip()
                if acc_str.isdigit():
                    candidate = int(acc_str)
                    if 0 <= candidate <= 350:
                        acc = candidate
            if acc == 0 and len(line) > 34:
                acc_region = line[34 : min(42, len(line))]
                acc_matches = INT_PATTERN.findall(acc_region)
                if acc_matches:
                    longest = max(acc_matches, key=len)
                    if 0 < len(longest) <= 5:
                        try:
                            candidate = int(longest)
                            if 0 <= candidate <= 350:
                                acc = candidate
                                acc_idx = acc_region.rfind(longest)
                                acc_end_pos = 34 + acc_idx + len(longest)
                        except ValueError:
                            pass

            hbond_energies = []
            hb_start = max(acc_end_pos + 1, 38)
            if len(line) > hb_start:
                hb_matches = HB_PATTERN.findall(line[hb_start:])
                for _, e in hb_matches[:4]:
                    try:
                        hbond_energies.append(float(e))
                    except ValueError:
                        hbond_energies.append(0.0)
            while len(hbond_energies) < 4:
                hbond_energies.append(0.0)
            hbond_energy = sum(hbond_energies)
            n_hbonds = sum(1 for e in hbond_energies if abs(e) > 0.5)

            rows.append(
                dict(
                    ResID=res_id,
                    Chain=chain,
                    AA=aa,
                    ACC=acc,
                    HBond_Energy=hbond_energy,
                    n_hbonds=n_hbonds,
                )
            )
    if not rows:
        raise ValueError(f"Missing classic DSSP residue table in {file_path}")
    return pd.DataFrame(rows)


def calculate_dihedrals(structure):
    from Bio.PDB.Polypeptide import CaPPBuilder

    out = []
    for pp in CaPPBuilder().build_peptides(structure[0]):
        angles = pp.get_phi_psi_list()
        for i, res in enumerate(pp):
            rid = res.get_id()[1]
            if not (res.has_id("N") and res.has_id("CA") and res.has_id("C")):
                out.append({"ResID": rid, "Phi": None, "Psi": None})
                continue
            phi, psi = angles[i] if i < len(angles) else (None, None)
            out.append(
                {
                    "ResID": rid,
                    "Phi": math.degrees(phi) if phi is not None else None,
                    "Psi": math.degrees(psi) if psi is not None else None,
                }
            )
    return pd.DataFrame(out)


def compare_dihedrals(wt_df, mut_df):
    merged = pd.merge(wt_df, mut_df, on="ResID", suffixes=("_wt", "_mut"))
    if merged.empty:
        return 0.0, 0.0, 0.0
    phi_w = merged["Phi_wt"].to_numpy(float)
    phi_m = merged["Phi_mut"].to_numpy(float)
    psi_w = merged["Psi_wt"].to_numpy(float)
    psi_m = merged["Psi_mut"].to_numpy(float)
    vm = ~(np.isnan(phi_w) | np.isnan(phi_m))
    vp = ~(np.isnan(psi_w) | np.isnan(psi_m))
    pd_ = angular_diff_deg(phi_w[vm], phi_m[vm])
    sd_ = angular_diff_deg(psi_w[vp], psi_m[vp])
    phi_mean = float(pd_.mean()) if pd_.size else 0.0
    psi_mean = float(sd_.mean()) if sd_.size else 0.0
    n_valid = pd_.size + sd_.size
    n_large = int((pd_ > 30).sum() + (sd_ > 30).sum())
    return phi_mean, psi_mean, (n_large / n_valid if n_valid else 0.0)


def compare_dihedrals_at_site(wt_df, mut_df, site_pos, window=0):
    if site_pos is None:
        return None, None, None, None
    merged = pd.merge(wt_df, mut_df, on="ResID", suffixes=("_wt", "_mut"))
    if merged.empty:
        return None, None, None, None

    def _diff(row, col):
        a = row[f"{col}_wt"]
        b = row[f"{col}_mut"]
        if pd.isna(a) or pd.isna(b):
            return None
        return float(angular_diff_deg(a, b))

    site_row = merged[merged["ResID"] == site_pos]
    phi_at = psi_at = None
    if not site_row.empty:
        phi_at = _diff(site_row.iloc[0], "Phi")
        psi_at = _diff(site_row.iloc[0], "Psi")

    phi_neigh = psi_neigh = None
    if window > 0:
        neigh = merged[np.abs(merged["ResID"] - site_pos) <= window]
        phi_diffs = [d for d in (_diff(r, "Phi") for _, r in neigh.iterrows()) if d is not None]
        psi_diffs = [d for d in (_diff(r, "Psi") for _, r in neigh.iterrows()) if d is not None]
        if phi_diffs:
            phi_neigh = float(np.mean(phi_diffs))
        if psi_diffs:
            psi_neigh = float(np.mean(psi_diffs))

    return phi_at, psi_at, phi_neigh, psi_neigh


def calculate_local_strain_aligned(wt_structure, mut_structure, R, t, cutoff=13.0):
    wt_res = {r.get_id()[1]: r for r in wt_structure.get_residues() if "CA" in r}
    mut_res = {r.get_id()[1]: r for r in mut_structure.get_residues() if "CA" in r}
    common = sorted(set(wt_res) & set(mut_res))
    if len(common) < 2:
        return [], []
    ref_c, mut_c, ids = [], [], []
    for rid in common:
        rc = wt_res[rid]["CA"].get_coord()
        mc = mut_res[rid]["CA"].get_coord()
        if np.all(np.isfinite(rc)) and np.all(np.isfinite(mc)):
            ref_c.append(rc)
            mut_c.append(mc)
            ids.append(rid)
    if len(ids) < 2:
        return [], []
    ref_c = np.array(ref_c)
    mut_c = np.array(mut_c)
    if R is not None and t is not None:
        mut_c = (R @ mut_c.T).T + t
    ref_d = cdist(ref_c, ref_c)
    mut_d = cdist(mut_c, mut_c)
    strains = []
    for i in range(len(ids)):
        nb = np.where(ref_d[i] < cutoff)[0]
        if len(nb) < 2:
            strains.append(0.0)
            continue
        diffs = mut_d[i, nb] - ref_d[i, nb]
        mask = nb != i
        strains.append(float(np.sqrt(np.mean(diffs[mask] ** 2))) if mask.any() else 0.0)
    return ids, strains


def calculate_global_rmsd_and_alignment(wt, mut, plddt_cutoff=PLDDT_THRESHOLD, min_ref=3):
    wt_r = {r.get_id()[1]: r for r in wt[0].get_residues() if "CA" in r}
    mut_r = {r.get_id()[1]: r for r in mut[0].get_residues() if "CA" in r}
    common = sorted(set(wt_r) & set(mut_r))
    if len(common) < min_ref:
        return None
    wt_all = np.array([wt_r[i]["CA"].get_coord() for i in common])
    mut_all = np.array([mut_r[i]["CA"].get_coord() for i in common])
    valid = np.all(np.isfinite(wt_all), 1) & np.all(np.isfinite(mut_all), 1)
    ref_mask = valid & np.array(
        [wt_r[i]["CA"].get_bfactor() > plddt_cutoff for i in common], dtype=bool
    )
    if ref_mask.sum() < min_ref:
        ref_mask = valid
    P = wt_all[ref_mask]
    Q = mut_all[ref_mask]
    R, t = kabsch_superposition(P, Q)
    Qa = (R @ Q.T).T + t

    return {
        "max_ca_distance": float(np.linalg.norm(P - Qa, axis=1).max()),
        "R": R,
        "t": t,
        "common_ids": common,
        "wt_coords_all": wt_all,
        "mut_coords_all": mut_all,
    }


def calculate_site_local_rmsd(aln, site_pos, radius):
    if aln is None or site_pos is None:
        return None
    try:
        idx = aln["common_ids"].index(site_pos)
    except ValueError:
        return None
    wt_c = aln["wt_coords_all"]
    mut_c = aln["mut_coords_all"]
    mut_a = (aln["R"] @ mut_c.T).T + aln["t"]
    mask = np.linalg.norm(wt_c - wt_c[idx], axis=1) <= radius
    if mask.sum() < 3:
        return None
    return float(np.sqrt(np.mean(np.sum((wt_c[mask] - mut_a[mask]) ** 2, axis=1))))


def calculate_site_displacements(aln, site_pos, window=5):
    if aln is None or site_pos is None:
        return None, None
    try:
        idx = aln["common_ids"].index(site_pos)
    except ValueError:
        return None, None
    wt_c = aln["wt_coords_all"]
    mut_c = aln["mut_coords_all"]
    mut_a = (aln["R"] @ mut_c.T).T + aln["t"]
    per_residue = np.linalg.norm(wt_c - mut_a, axis=1)
    at_site = float(per_residue[idx])
    neigh_mask = np.abs(np.array(aln["common_ids"]) - site_pos) <= window
    neigh_max = float(per_residue[neigh_mask].max()) if neigh_mask.any() else None
    return at_site, neigh_max


def calculate_salt_bridges(structure, cutoff=4.0):
    pos, neg = [], []
    for chain in structure[0]:
        for res in chain:
            aa = THREE_TO_ONE.get(res.get_resname().upper())
            if aa in POSITIVE_AA:
                if aa == "R":
                    atoms = [a for a in res if a.get_name() in ("NH1", "NH2")]
                elif aa == "K":
                    atoms = [a for a in res if a.get_name() == "NZ"]
                elif aa == "H":
                    atoms = [a for a in res if a.get_name() in ("NE2", "ND1")]
                else:
                    atoms = []
                pos.extend(atoms)
            elif aa in NEGATIVE_AA:
                if aa == "D":
                    atoms = [a for a in res if a.get_name() in ("OD1", "OD2")]
                elif aa == "E":
                    atoms = [a for a in res if a.get_name() in ("OE1", "OE2")]
                else:
                    atoms = []
                neg.extend(atoms)
    if not pos or not neg:
        return 0
    tree = KDTree(np.array([a.get_coord() for a in neg]))
    return sum(
        1 for c in np.array([a.get_coord() for a in pos]) if tree.query_ball_point(c, cutoff)
    )


def calculate_hbond_network(structure, cutoff=3.5):
    atoms, coords = [], []
    names = {"N", "O", "ND1", "ND2", "NE", "NE1", "NE2", "NZ", "OD1", "OD2", "OE1", "OE2"}
    for chain in structure[0]:
        for res in chain:
            if THREE_TO_ONE.get(res.get_resname().upper()):
                for a in res:
                    if a.get_name() in names:
                        atoms.append(a)
                        coords.append(a.get_coord())
    if not atoms:
        return 0
    tree = KDTree(np.array(coords))
    n = 0
    for i, d in enumerate(atoms):
        for j in tree.query_ball_point(coords[i], cutoff):
            if i != j and d.get_parent() != atoms[j].get_parent():
                n += 1
    return n // 2


def pymol_rmsd(wt, mut):
    # Only our two selections are used. This program runs in its own process.
    try:
        cmd.load(str(wt), "refmodel")
        cmd.load(str(mut), "altmodel")
        sel = f" and name CA and b>{PLDDT_THRESHOLD}"
        a, b = "altmodel" + sel, "refmodel" + sel
        if not cmd.count_atoms(a) or not cmd.count_atoms(b):
            return None
        return round(cmd.align(a, b)[0], 3)
    finally:
        cmd.delete("altmodel")
        cmd.delete("refmodel")


class Model:
    def __init__(self, path):
        self.path = path
        self.structure = PDBParser(QUIET=True).get_structure("model", str(path))
        self.dssp = parse_dssp(path.with_suffix(".dssp"))
        residues = [r for r in self.structure[0].get_residues() if "CA" in r]
        ids = list(range(1, len(residues) + 1))
        if (
            len(self.structure) != 1
            or len(self.structure[0]) != 1
            or len(ids) < 3
            or [r.id[1] for r in residues] != ids
            or self.dssp.ResID.tolist() != ids
        ):
            raise ValueError(
                f"{path}: expected one continuous chain numbered from 1 with matching DSSP indices"
            )
        self.sequence = "".join(THREE_TO_ONE[r.resname] for r in residues)
        self.ca = np.array([r["CA"].coord for r in residues])
        self.conf = np.clip([float(r["CA"].bfactor) for r in residues], 0, 100)
        self.angles = calculate_dihedrals(self.structure)
        self.salt = calculate_salt_bridges(self.structure)
        self.hb = calculate_hbond_network(self.structure)
        self.total = self.dssp.ACC.sum()
        self.hydro = self.dssp.loc[self.dssp.AA.isin(HYDROPHOBIC), "ACC"].sum()

    def contacts(self, i):
        return len(KDTree(self.ca).query_ball_point(self.ca[i], 8.0)) - 1


def rounded(x, places=3):
    return None if x is None else round(x, places)


def compare(w, m, variant):
    aa, alt = variant[0], variant[-1]
    pos = int(variant[1:-1])
    i = pos - 1
    if (
        not 0 <= i < len(w.sequence)
        or w.sequence[i] != aa
        or m.sequence != w.sequence[:i] + alt + w.sequence[i + 1 :]
    ):
        raise ValueError(f"{m.path}: sequence does not match {variant} relative to WT")
    if w.dssp.Chain.tolist() != m.dssp.Chain.tolist():
        raise ValueError("WT and mutant DSSP chain IDs differ")
    # Preserve study precision before normalizing the geometry and strain terms.
    rg = round(float(np.sqrt(np.mean(np.sum((w.ca - w.ca.mean(0)) ** 2, axis=1)))), 3)
    aln = calculate_global_rmsd_and_alignment(w.structure, m.structure)
    disp, peak = calculate_site_displacements(aln, pos)
    ids, strains = calculate_local_strain_aligned(w.structure, m.structure, aln["R"], aln["t"])
    baseline = round(float(np.mean(strains)), 3) + 0.01
    local = [v for j, v in zip(ids, strains) if abs(j - pos) <= 5]
    phi, psi, large = compare_dihedrals(w.angles, m.angles)
    ph, ps, pn, sn = compare_dihedrals_at_site(w.angles, m.angles, pos, window=5)
    a, b = w.dssp.iloc[i], m.dssp.iloc[i]
    aw, am = int(a.ACC), int(b.ACC)
    rsa_base = MAX_ASA.get(a.AA)
    exposed = int(aw / rsa_base < RSA_BURIED_THRESHOLD <= am / MAX_ASA[alt]) if rsa_base else None
    wc = w.contacts(i)
    nw, nm = len(w.dssp), len(m.dssp)
    return dict(
        RMSD_norm_Rg=safe_div(pymol_rmsd(w.path, m.path), rg),
        Max_ca_norm_Rg=safe_div(rounded(aln["max_ca_distance"]), rg),
        RMSD_local_norm_Rg=safe_div(rounded(calculate_site_local_rmsd(aln, pos, 10)), rg),
        RMSD_within_15A_of_site=rounded(calculate_site_local_rmsd(aln, pos, 15)),
        Displacement_at_site=rounded(disp),
        Displacement_neighborhood_max=rounded(peak),
        Local_Strain_site_norm=round(strains[ids.index(pos)], 3) / baseline,
        Local_Strain_neigh_norm=round(float(np.mean(local)), 3) / baseline,
        Phi_avg_diff=round(phi, 2),
        Psi_avg_diff=round(psi, 2),
        Phi_avg_diff_at_site=rounded(ph, 2),
        Psi_avg_diff_at_site=rounded(ps, 2),
        Phi_avg_diff_neighborhood=rounded(pn, 2),
        Psi_avg_diff_neighborhood=rounded(sn, 2),
        Large_Dihedral_prop=round(large, 4),
        dRSA=(am - aw) / MAX_ASA[aa],
        Buried_to_exposed=exposed,
        Contacts_relative_change=safe_div(m.contacts(i) - wc, wc),
        HBond_change_at_site=int(b.n_hbonds - a.n_hbonds),
        HBond_Energy_avg_diff=round(
            float(m.dssp.HBond_Energy.mean()) - float(w.dssp.HBond_Energy.mean()), 4
        ),
        HBonds_geometric_density_diff=round(m.hb / nm - w.hb / nw, 4),
        Salt_Bridges_density_diff=round(m.salt / nm - w.salt / nw, 4),
        Hydrophobic_SASA_density_diff=round(m.hydro / nm - w.hydro / nw, 1),
        Total_SASA_density_diff=round(m.total / nm - w.total / nw, 1),
        Avg_pLDDT_diff=round(float(m.conf.mean() - w.conf.mean()), 2),
        MutSite_pLDDT_diff=round(float(m.conf[i] - w.conf[i]), 4),
        pLDDT_drop_count_norm=round(float(np.mean((m.conf - w.conf) < -PLDDT_DROP_THRESHOLD)), 4),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("models", type=Path, help="Directory containing paired PDB and DSSP files")
    parser.add_argument("output", type=Path, help="Output TSV file")
    args = parser.parse_args()
    files = {}
    for path in sorted(args.models.glob("*rank_001*.pdb")):
        fields = path.stem.split("_")
        if len(fields) < 3 or not re.fullmatch(
            r"WT|[ACDEFGHIKLMNPQRSTVWY][1-9][0-9]*[ACDEFGHIKLMNPQRSTVWY]", fields[1]
        ):
            parser.error(f"Invalid filename: {path.name}")
        gene, variant = fields[:2]
        models = files.setdefault(gene, {})
        if variant in models:
            parser.error(f"Multiple rank_001 structures for {gene}_{variant}")
        models[variant] = path
    rows = []
    for gene, models in files.items():
        if "WT" not in models or len(models) < 2:
            parser.error(f"{gene} requires one WT and at least one substitution")
        wt = Model(models.pop("WT"))
        for variant, path in models.items():
            values = compare(wt, Model(path), variant)
            rows.append([gene, variant, variant, path.name] + [values[k] for k in FEATURES])
    if not rows:
        parser.error("No rank_001 PDB pairs found")
    df = pd.DataFrame(rows, columns=["Gene", "Variant_Type", "Mutation", "Mutant_File"] + FEATURES)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, sep="\t", index=False, na_rep="NA")
    print(f"Wrote {len(df)} variants to {args.output}")


if __name__ == "__main__":
    main()

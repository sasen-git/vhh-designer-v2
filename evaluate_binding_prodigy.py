#!/usr/bin/env python3
"""Predicted binding affinity for VHH:antigen complexes, with a CDR-vs-FR2-face
paratope breakdown.

Runs entirely locally (PRODIGY + AntPack + FreeSASA) — no sequence or structure
leaves the machine, which is what makes it safe for proprietary candidates.

Binding affinity is estimated by PRODIGY (Xue et al. 2016) from the
intermolecular contacts of a *predicted complex*. There is no reliable
sequence-only binder predictor, so this needs a docked structure as input.

Why the breakdown matters
-------------------------
Camelization mutates the former-VL FR2 face (IMGT 42/44/45/49/50/52). A
co-folding model can dock the antigen onto that face instead of onto the CDRs —
pseudo VH:VL packing — which yields an excellent-looking ΔG for a molecule that
is not a real binder. A good ΔG alone is therefore not evidence of binding.

So for every complex this also reports what fraction of the binder's interface
contacts come from the CDRs versus that FR2 face. A genuine, CDR-driven binder
has a high CDR fraction and a low FR2-face fraction.

Usage
-----
    python evaluate_binding_prodigy.py --pdb one_complex.pdb
    python evaluate_binding_prodigy.py --dir complexes/ --out paratope.csv

As a library
------------
    from evaluate_binding_prodigy import score_complex
    result = score_complex("complex.pdb")
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import warnings
from collections import defaultdict

warnings.filterwarnings("ignore")

from prodigy_prot.cli import parse_structure               # noqa: E402
from prodigy_prot.modules.prodigy import Prodigy            # noqa: E402
from antpack import SingleChainAnnotator                    # noqa: E402

# Former-VL interface positions (IMGT). The camelization hallmark tetrad
# (42/49/50/52) plus the adjacent FR2 face residues.
FR2_FACE_IMGT = {42, 44, 45, 49, 50, 52}

# IMGT CDR boundaries.
CDR_RANGES = {"cdr1": (27, 38), "cdr2": (56, 65), "cdr3": (105, 117)}

_3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

_ANN = SingleChainAnnotator(chains=["H"], scheme="imgt")


def imgt_region(pos_code: str):
    """IMGT position code (e.g. '45', '111A', '-') -> region label."""
    if not pos_code or pos_code == "-":
        return None
    num = int("".join(ch for ch in pos_code if ch.isdigit()))
    # FR2 face is checked first so it takes precedence over the framework label.
    if num in FR2_FACE_IMGT:
        return "fr2face"
    for name, (lo, hi) in CDR_RANGES.items():
        if lo <= num <= hi:
            return name
    return "fr"


def chain_residues(chain):
    """Ordered standard residues of a chain: (list_of_residue, seq_string)."""
    residues, seq = [], []
    for res in chain:
        aa = _3TO1.get(res.resname)
        if aa is None:
            continue
        residues.append(res)
        seq.append(aa)
    return residues, "".join(seq)


def identify_binder(model):
    """Return (binder_chain_id, antigen_chain_id, resnum->region map).

    The binder is whichever chain AntPack numbers as an antibody H chain, which
    makes this robust to the differing chain-order conventions of different
    prediction engines.
    """
    best = None
    for chain in model:
        residues, seq = chain_residues(chain)
        if len(seq) < 60:
            continue
        numbering, pid, _ctype, err = _ANN.analyze_seq(seq)
        if pid and pid > 0.7 and not err:
            if best is None or pid > best[1]:
                best = (chain.id, pid, residues, numbering)
    if best is None:
        return None, None, {}
    binder_id, _pid, residues, numbering = best
    region_by_resnum = {}
    for res, code in zip(residues, numbering):
        region_by_resnum[res.id[1]] = imgt_region(code)
    antigen_id = next((c.id for c in model if c.id != binder_id), None)
    return binder_id, antigen_id, region_by_resnum


def score_complex(pdb_path):
    """PRODIGY ΔG/Kd for a 2-chain complex plus a paratope-composition split."""
    models, _nc, _nr = parse_structure(pdb_path)
    model = models[0]
    binder_id, antigen_id, region_by_resnum = identify_binder(model)
    if binder_id is None or antigen_id is None:
        raise RuntimeError("could not identify binder/antigen chains")

    prod = Prodigy(model, selection=[antigen_id, binder_id], temp=25.0)
    prod.predict()

    # Classify the binder-side residue of every intermolecular contact.
    region_contacts = defaultdict(int)
    binder_iface_res = defaultdict(set)
    for r1, r2 in prod.ic_network:
        b = r1 if r1.parent.id == binder_id else (r2 if r2.parent.id == binder_id else None)
        if b is None:
            continue
        region = region_by_resnum.get(b.id[1], "fr")
        region_contacts[region] += 1
        binder_iface_res[region].add(b.id[1])

    n_contacts = sum(region_contacts.values())
    n_res = sum(len(v) for v in binder_iface_res.values())
    cdr_c = sum(region_contacts[k] for k in CDR_RANGES)
    fr2_c = region_contacts["fr2face"]
    return {
        "ba_val": round(prod.ba_val, 2),
        "kd_M": prod.kd_val,
        "n_contacts": n_contacts,
        "cdr_contacts": cdr_c,
        "fr2face_contacts": fr2_c,
        "fr_other_contacts": region_contacts["fr"],
        "cdr_frac": round(cdr_c / n_contacts, 3) if n_contacts else 0.0,
        "fr2face_frac": round(fr2_c / n_contacts, 3) if n_contacts else 0.0,
        "n_iface_res": n_res,
        "binder_chain": binder_id,
        "antigen_chain": antigen_id,
    }


COLS = ["name", "ba_val", "kd_nM", "n_contacts", "cdr_contacts",
        "fr2face_contacts", "fr_other_contacts", "cdr_frac", "fr2face_frac",
        "n_iface_res", "binder_chain", "antigen_chain"]


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--pdb", help="score a single complex PDB")
    src.add_argument("--dir", help="score every *.pdb in this directory")
    ap.add_argument("--out", help="write a per-complex CSV here")
    args = ap.parse_args()

    paths = [args.pdb] if args.pdb else sorted(glob.glob(os.path.join(args.dir, "*.pdb")))
    if not paths:
        print("No complex PDBs found.")
        return

    if args.pdb and not args.out:
        print(json.dumps(score_complex(args.pdb), indent=2, default=str))
        return

    rows = []
    for p in paths:
        name = os.path.splitext(os.path.basename(p))[0]
        try:
            r = score_complex(p)
        except Exception as e:  # noqa: BLE001
            print(f"  SKIP {name}: {e}")
            continue
        r["name"] = name
        r["kd_nM"] = round(r.pop("kd_M") * 1e9, 2)
        rows.append(r)

    if not rows:
        print("Nothing scored.")
        return

    rows.sort(key=lambda r: -r["cdr_frac"])
    print(f"\n{'complex':<36}{'CDR%':>6}{'FR2%':>6}{'dG':>8}{'Kd(nM)':>10}{'#ct':>6}")
    print("-" * 72)
    for r in rows:
        print(f"{r['name'][:35]:<36}{r['cdr_frac']*100:>5.0f}%{r['fr2face_frac']*100:>5.0f}%"
              f"{r['ba_val']:>8.1f}{r['kd_nM']:>10.1f}{r['n_contacts']:>6}")
    print("\nMore negative dG = stronger predicted affinity. A high FR2-face % flags "
          "the\ncamelization docking artifact (framework, not CDRs, driving the interface).")

    if args.out:
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {args.out}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Fold candidate:target complexes on the structure service, then score binding
locally and report contact-location and energy estimates.

This is the closing stage of the pipeline. It replaces three earlier one-off
screening scripts (per-run candidate screens plus a separate parent-baseline
refold) with a single tool: the target and the candidates are always supplied as
input files, so no sequence is ever embedded in source.

    python screen_binding.py \
        --candidates top_candidates.json \
        --target target_domain.fasta \
        --engine boltz \
        --out-dir results/my_run

`--candidates` is a JSON list of objects with at least ``name`` and
``sequence``; any other keys (plddt, esm2_loss, patch_score, ...) are namespaced in the output CSV as input_metadata_json. Mark the parent/reference molecule with
``"baseline": true`` so it is labelled in the ranking rather than competing.

`--target` is a FASTA or plain-text file holding the antigen chain.

Operational notes
-----------------
* All jobs are submitted up front so they run concurrently on the cluster, then
  polled together — one stuck job cannot block the batch.
* An overall deadline bounds the run, and any job still pending at the deadline
  is explicitly cancelled so it cannot keep holding a GPU.
* Pre-computing the MSA for a complex before submitting (with chains in
  canonical sorted order, so the service's MSA hash matches the cached entry)
  avoids spending GPU time recomputing an alignment that already exists.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time

import requests

import esmfold_heimdall as EH
from fold_complex_heimdall import _build_fasta, _submit_complex

def result_row(name, metadata, payload, scores):
    """Keep prior input measurements separate from newly computed outputs."""
    return {
        'name': name, 'baseline': bool(metadata.get('baseline', False)),
        'iptm': payload.get('iptm'), 'complex_plddt': payload.get('complex_plddt'),
        'dG': scores['ba_val'], 'kd_nM': round(scores['kd_M'] * 1e9, 1),
        'cdr_frac': scores['cdr_frac'], 'fr2face_frac': scores['fr2face_frac'],
        'n_contacts': scores['n_contacts'],
        'input_metadata_json': json.dumps({k: v for k, v in metadata.items()
            if k not in ('name','sequence','baseline')}, sort_keys=True),
    }


def read_target(path: str) -> str:
    """Read a single protein chain from FASTA or plain text."""
    seq = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith((">", "#", ";")):
                continue
            seq.append(line)
    s = "".join(seq).upper().replace(" ", "")
    if not s.isalpha():
        raise ValueError(f"{path}: target does not look like a protein sequence")
    return s


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", required=True, help="JSON list of {name, sequence, ...}")
    ap.add_argument("--target", required=True, help="FASTA/text file with the antigen chain")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--engine", default="boltz", choices=("boltz", "protenix", "alphafold"))
    ap.add_argument("--env", default="prod")
    ap.add_argument("--deadline-min", type=float, default=45.0,
                    help="overall wall-clock budget; unfinished jobs are cancelled")
    ap.add_argument("--poll-sec", type=float, default=30.0)
    ap.add_argument("--rank", default="none", choices=("none", "cdr", "dg"),
                    help="none = input order; cdr = descriptive CDR contact fraction; dg = estimated binding energy")
    args = ap.parse_args()

    target = read_target(args.target)
    cands = json.load(open(args.candidates))
    if not isinstance(cands, list) or not cands:
        print("--candidates must be a non-empty JSON list", file=sys.stderr)
        return 2

    cx_dir = os.path.join(args.out_dir, "complexes")
    os.makedirs(cx_dir, exist_ok=True)

    base, headers = EH._base_url(args.env), EH._headers()
    job_type = f"protein.structure.{args.engine}"
    version = EH.resolve_worker_version(job_type, args.env)
    print(f"[screen] {job_type} @ {version} — {len(cands)} complex(es)", file=sys.stderr)

    # -- submit everything first ------------------------------------------- #
    pending, meta = {}, {}
    for c in cands:
        name = c["name"]
        meta[name] = c
        fasta = _build_fasta([("A", target), ("B", c["sequence"])])
        try:
            jid = _submit_complex(fasta, job_type, version, args.env, headers)
            pending[name] = jid
            print(f"[screen] submitted {jid}  {name}", file=sys.stderr)
        except Exception as e:  # noqa: BLE001
            print(f"[screen] SUBMIT FAILED {name}: {e}", file=sys.stderr)

    # -- poll them together, bounded by one deadline ------------------------ #
    rows = []
    deadline = time.monotonic() + args.deadline_min * 60
    while pending and time.monotonic() < deadline:
        time.sleep(args.poll_sec)
        for name, jid in list(pending.items()):
            try:
                js = requests.get(f"{base}/jobs/{jid}", headers=headers,
                                  timeout=20).json().get("job_status", {})
            except Exception:
                continue                       # transient; retry next sweep
            status = js.get("status")
            if status == "SUCCESS":
                del pending[name]
                payload = js["response_payload"]
                pdb_path = os.path.join(cx_dir, f"{name}.pdb")
                try:
                    open(pdb_path, "w").write(
                        requests.get(payload["file"], timeout=60).text)
                    b = score_complex(pdb_path)
                except Exception as e:  # noqa: BLE001
                    print(f"[screen] SCORING FAILED {name}: {e}", file=sys.stderr)
                    continue
                m = meta[name]
                rows.append(result_row(name, m, payload, b))
                print(f"[screen] DONE {name}: CDR%={b['cdr_frac']*100:.0f} "
                      f"FR2%={b['fr2face_frac']*100:.0f} dG={b['ba_val']}", file=sys.stderr)
            elif status in ("FAILURE", "REVOKED"):
                del pending[name]
                print(f"[screen] {status} {name}: {js.get('error')}", file=sys.stderr)

    # -- release anything still running ------------------------------------ #
    for name, jid in pending.items():
        try:
            requests.put(f"{base}/jobs/{jid}/cancel", headers=headers, timeout=20)
            print(f"[screen] deadline reached -> cancelled {jid} ({name})", file=sys.stderr)
        except Exception as e:  # noqa: BLE001
            print(f"[screen] could not cancel {jid}: {e}", file=sys.stderr)

    if not rows:
        print("No complexes scored.")
        return 1

    # -- rank, report, persist --------------------------------------------- #
    if args.rank == "cdr":
        rows.sort(key=lambda r: (-r["cdr_frac"], r["dG"]))
    elif args.rank == "dg":
        rows.sort(key=lambda r: r["dG"])
    else:
        order = {c["name"]: i for i, c in enumerate(cands)}
        rows.sort(key=lambda r: order[r["name"]])

    out_csv = os.path.join(args.out_dir, "binding_screen.csv")
    cols = list(dict.fromkeys(
        ["name", "baseline", "cdr_frac", "fr2face_frac", "dG", "kd_nM", "iptm",
         "complex_plddt", "n_contacts"] + [k for r in rows for k in r]))
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print(f"\n{'candidate':<34}{'CDR%':>6}{'FR2%':>6}{'dG':>8}{'Kd(nM)':>10}{'ipTM':>7}{'#ct':>6}")
    print("-" * 77)
    for r in rows:
        tag = f"{r['name'][:29]} *" if r["baseline"] else r["name"][:33]
        print(f"{tag:<34}{r['cdr_frac']*100:>5.0f}%{r['fr2face_frac']*100:>5.0f}%"
              f"{r['dG']:>8.1f}{r['kd_nM']:>10.1f}{(r['iptm'] if r['iptm'] is not None else float('nan')):>7.2f}{r['n_contacts']:>6}")
    if any(r["baseline"] for r in rows):
        print("\n  * = reference baseline. A candidate only counts as an improvement if it "
              "beats\n    the baseline on BOTH paratope quality (CDR%) and affinity (dG).")
    print(f"\n{len(rows)}/{len(cands)} scored. Unfinished: {sorted(pending)}")
    print(f"Saved: {out_csv}  |  complex PDBs in {cx_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

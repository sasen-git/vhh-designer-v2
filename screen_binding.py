#!/usr/bin/env python3
"""Fold candidate:target complexes on the structure service, then score binding
locally and rank by paratope quality.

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
``sequence``; any other keys (plddt, esm2_loss, patch_score, ...) are carried
through to the output CSV. Mark the parent/reference molecule with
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
from evaluate_binding_prodigy import score_complex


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
    ap.add_argument("--rank", default="cdr", choices=("cdr", "dg"),
                    help="cdr = paratope quality first (default); dg = raw affinity first")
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
                rows.append({
                    "name": name,
                    "baseline": bool(m.get("baseline", False)),
                    "iptm": round(payload.get("iptm") or 0, 3),
                    "complex_plddt": round(payload.get("complex_plddt") or 0, 3),
                    "dG": b["ba_val"],
                    "kd_nM": round(b["kd_M"] * 1e9, 1),
                    "cdr_frac": b["cdr_frac"],
                    "fr2face_frac": b["fr2face_frac"],
                    "n_contacts": b["n_contacts"],
                    **{k: v for k, v in m.items()
                       if k not in ("name", "sequence", "baseline")},
                })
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
    else:
        rows.sort(key=lambda r: r["dG"])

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
              f"{r['dG']:>8.1f}{r['kd_nM']:>10.1f}{r['iptm']:>7.2f}{r['n_contacts']:>6}")
    if any(r["baseline"] for r in rows):
        print("\n  * = reference baseline. A candidate only counts as an improvement if it "
              "beats\n    the baseline on BOTH paratope quality (CDR%) and affinity (dG).")
    print(f"\n{len(rows)}/{len(cands)} scored. Unfinished: {sorted(pending)}")
    print(f"Saved: {out_csv}  |  complex PDBs in {cx_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

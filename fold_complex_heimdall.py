#!/usr/bin/env python3
"""Fold VHH:antigen (or any 2-chain) complexes on Heimdall (Boltz / Protenix).

Companion to esmfold_heimdall.py, reusing its submit/poll/auth plumbing. The
only difference is the request payload: complex predictors take a multi-chain
FASTA, e.g.
    {"fasta": ">A|PROTEIN\\n<antigen>\\n>B|PROTEIN\\n<binder>\\n"}

VPN required; internal service only (no public MSA/database submission).

    from fold_complex_heimdall import fold_complexes
    res = fold_complexes([("cand1", antigen_seq, vhh_seq)], engine="boltz")
    # res["cand1"] -> Boltz response dict incl. 'file' (PDB URL), 'iptm', ...
"""
from __future__ import annotations

import sys
import time
from typing import Any, Dict, List, Tuple

import requests

import esmfold_heimdall as EH

VALID_ENGINES = ("boltz", "protenix", "alphafold")


def _build_fasta(chains: List[Tuple[str, str]]) -> str:
    return "".join(f">{cid}|PROTEIN\n{seq}\n" for cid, seq in chains)


def _submit_complex(fasta: str, job_type: str, job_version: str, env: str,
                    headers: Dict[str, str]) -> str:
    body = {"job_type": job_type, "job_version": job_version,
            "request_payload": {"fasta": fasta}}
    resp = requests.post(f"{EH._base_url(env)}/jobs", json=body, headers=headers,
                         timeout=EH.SUBMIT_TIMEOUT_SEC)
    try:
        resp.raise_for_status()
    except requests.HTTPError as e:
        raise RuntimeError(f"Complex submit failed ({resp.status_code}): {resp.text}") from e
    return resp.json()["job_id"]


def fold_complexes(
    pairs: List[Tuple[str, str, str]],
    engine: str = "boltz",
    env: str = "prod",
    job_version: str | None = None,
    verbose: bool = True,
) -> Dict[str, Dict[str, Any]]:
    """Fold antigen:binder complexes.

    pairs: list of (name, antigen_seq, binder_seq). Antigen is chain A, binder B.
    Returns {name: response_payload} (per-item {"error": ...} on failure).
    """
    if engine not in VALID_ENGINES:
        raise ValueError(f"engine must be one of {VALID_ENGINES}, got {engine!r}")

    job_type = f"protein.structure.{engine}"
    headers = EH._headers()
    if job_version is None:
        job_version = EH.resolve_worker_version(job_type, env)
    if verbose:
        print(f"[complex] {job_type} @ {job_version} on {env} ({len(pairs)} complex(es))",
              file=sys.stderr)

    job_ids: Dict[str, str] = {}
    for name, antigen, binder in pairs:
        fasta = _build_fasta([("A", antigen), ("B", binder)])
        try:
            job_ids[name] = _submit_complex(fasta, job_type, job_version, env, headers)
            if verbose:
                print(f"[complex] submitted {job_ids[name]}  ({name})", file=sys.stderr)
        except Exception as e:  # noqa: BLE001
            job_ids[name] = ""
            if verbose:
                print(f"[complex] SUBMIT FAILED {name}: {e}", file=sys.stderr)

    results: Dict[str, Dict[str, Any]] = {}
    for name, jid in job_ids.items():
        if not jid:
            results[name] = {"error": "submission failed"}
            continue
        try:
            results[name] = EH._poll_job(jid, env, headers)
            if verbose:
                r = results[name]
                iptm = r.get("iptm") if isinstance(r, dict) else None
                print(f"[complex] DONE {jid}  iptm={iptm}", file=sys.stderr)
        except Exception as e:  # noqa: BLE001
            results[name] = {"error": str(e), "job_id": jid}
            if verbose:
                print(f"[complex] FAILED {jid}: {e}", file=sys.stderr)
    return results

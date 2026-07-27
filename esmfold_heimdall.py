#!/usr/bin/env python3
"""Submit ESMFold / ESMFold2 jobs to the Heimdall structure-prediction API.

Standalone — the ONLY third-party dependency is `requests`
(`pip install requests`). No Ordaos/apollo packages required. Just be on the VPN.

Usage as a library
------------------
    from esmfold_heimdall import fold

    # one sequence
    result = fold("MKTAYIAKQR...")

    # many sequences
    results = fold(["MKTAYIAKQR...", "GSHML..."])          # -> {sequence: result}

    # ESMFold2 instead of ESMFold, on a different env
    results = fold(seqs, model="esmfold2", env="prod")

Each result dict comes straight from the worker and includes:
    sequence, sequence_name, pLDDT_score, pLDDT_score_per_residue,
    ss3, ss8, asa, model, file  (an Azure blob URL to the predicted PDB)

Usage from the command line
---------------------------
    python esmfold_heimdall.py MKTAYIAKQR... GSHML...
    python esmfold_heimdall.py --file seqs.txt --model esmfold2 --out ./results
    python esmfold_heimdall.py --file seqs.txt --json results.json

`--file` takes one sequence per line (blank lines and `#` comments ignored);
lines may optionally be `name,SEQUENCE` or `name<TAB>SEQUENCE`.
"""

from __future__ import annotations

import argparse
import getpass
import json
import os
import sys
import time
from typing import Any, Dict, List, Union

import requests

# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #

# The structure-prediction service endpoint is deployment-specific and is not
# hardcoded here. Point the client at your deployment with either:
#
#   HEIMDALL_BASE_URL       full base URL, used verbatim (highest precedence)
#   HEIMDALL_HOST_TEMPLATE  a template with {env} and {provider} placeholders
#   HEIMDALL_PROVIDER       fills {provider} (default: gcp)
#
# e.g.  export HEIMDALL_HOST_TEMPLATE='https://heimdall.{env}.{provider}.example.internal'
HOST_TEMPLATE = "https://heimdall.{env}.{provider}.invalid"
PROVIDER = os.environ.get("HEIMDALL_PROVIDER", "gcp")
VALID_MODELS = ("esmfold", "esmfold2")

POLL_INTERVAL_SEC = 15      # how often to check each job's status
POLL_TIMEOUT_SEC = 60 * 60  # give up on a single job after this long
SUBMIT_TIMEOUT_SEC = 60     # per-HTTP-request timeout


def _base_url(env: str) -> str:
    explicit = os.environ.get("HEIMDALL_BASE_URL")
    if explicit:
        return explicit.rstrip("/")
    template = os.environ.get("HEIMDALL_HOST_TEMPLATE", HOST_TEMPLATE)
    url = template.format(env=env, provider=PROVIDER)
    if url.endswith(".invalid"):
        raise RuntimeError(
            "No structure-prediction endpoint configured. Set HEIMDALL_BASE_URL "
            "or HEIMDALL_HOST_TEMPLATE (see the comment at the top of this file)."
        )
    return url


def _headers() -> Dict[str, str]:
    try:
        account = getpass.getuser()
    except Exception:
        account = "unknown"
    # These headers are informational (attribution/routing). Access is gated at
    # the network layer, not by any token here.
    return {
        "Content-Type": "application/json",
        "accept": "application/json",
        "X-Account": account,
        "X-Org": os.environ.get("HEIMDALL_ORG", "ordaos-bio"),
        "X-Source": "esmfold_heimdall_script",
    }


# --------------------------------------------------------------------------- #
# Worker-version resolution
# --------------------------------------------------------------------------- #

def _version_sort_key(version: str):
    """Sort key mirroring Heimdall's 'latest usable semver' selection.

    Versions look like ``0.11.11-tags-release-20260715-0002.1``. We sort by
    (major, minor, patch) numerically, then by the trailing prerelease string
    (which embeds a date, so lexical order tracks recency). Versions with a
    major >= 1000 are junk from a naming bug and get filtered out before this.
    """
    core = version.split("-", 1)[0]
    rest = version[len(core):]
    parts = core.split(".")
    nums = []
    for p in parts[:3]:
        try:
            nums.append(int(p))
        except ValueError:
            nums.append(0)
    while len(nums) < 3:
        nums.append(0)
    return (nums[0], nums[1], nums[2], rest)


def resolve_worker_version(job_type: str, env: str) -> str:
    """Return the latest non-deprecated worker version for a job type."""
    url = f"{_base_url(env)}/workers/{job_type}"
    resp = requests.get(url, headers={"accept": "application/json"}, timeout=SUBMIT_TIMEOUT_SEC)
    resp.raise_for_status()
    workers = resp.json()

    candidates = [
        w["worker_version"]
        for w in workers
        if w.get("deprecated_at") is None
        and _version_sort_key(w["worker_version"])[0] < 1000
    ]
    if not candidates:
        raise RuntimeError(f"No usable (non-deprecated) workers found for {job_type!r} in env {env!r}.")

    return max(candidates, key=_version_sort_key)


# --------------------------------------------------------------------------- #
# Submit + poll
# --------------------------------------------------------------------------- #

def _submit_job(sequence: str, job_type: str, job_version: str, env: str, headers: Dict[str, str]) -> str:
    body = {
        "job_type": job_type,
        "job_version": job_version,
        "request_payload": {"sequence": sequence},
    }
    resp = requests.post(f"{_base_url(env)}/jobs", json=body, headers=headers, timeout=SUBMIT_TIMEOUT_SEC)
    try:
        resp.raise_for_status()
    except requests.HTTPError as e:
        raise RuntimeError(f"Job submission failed ({resp.status_code}): {resp.text}") from e
    return resp.json()["job_id"]


def _poll_job(job_id: str, env: str, headers: Dict[str, str]) -> Dict[str, Any]:
    url = f"{_base_url(env)}/jobs/{job_id}"
    deadline = time.monotonic() + POLL_TIMEOUT_SEC
    while time.monotonic() < deadline:
        resp = requests.get(url, headers=headers, timeout=SUBMIT_TIMEOUT_SEC)
        resp.raise_for_status()
        status_block = resp.json().get("job_status", {})
        status = status_block.get("status")
        if status == "SUCCESS":
            return status_block["response_payload"]
        if status in ("FAILURE", "REVOKED"):
            raise RuntimeError(f"Job {job_id} ended with status {status}: {status_block.get('error')}")
        time.sleep(POLL_INTERVAL_SEC)
    raise TimeoutError(f"Job {job_id} did not finish within {POLL_TIMEOUT_SEC}s.")


def fold(
    sequences: Union[str, List[str]],
    model: str = "esmfold",
    env: str = "prod",
    job_version: str | None = None,
    verbose: bool = True,
) -> Union[Dict[str, Any], Dict[str, Dict[str, Any]]]:
    """Fold one or more protein sequences via Heimdall.

    Args:
        sequences: a single sequence string, or a list of sequence strings.
        model:     "esmfold" (default) or "esmfold2".
        env:       Heimdall environment; defaults to "prod".
        job_version: pin a specific worker version; None resolves the latest.
        verbose:   print progress to stderr.

    Returns:
        * str input  -> a single result dict.
        * list input -> {sequence: result_dict} (failures map to {"error": ...}).
    """
    if model not in VALID_MODELS:
        raise ValueError(f"model must be one of {VALID_MODELS}, got {model!r}")

    single = isinstance(sequences, str)
    seqs = [sequences] if single else list(sequences)
    if not seqs:
        return {} if not single else {}

    job_type = f"protein.structure.{model}"
    headers = _headers()

    if job_version is None:
        job_version = resolve_worker_version(job_type, env)
    if verbose:
        print(f"[esmfold] {job_type} @ {job_version} on {env} ({len(seqs)} sequence(s))", file=sys.stderr)

    # Submit everything first so the jobs run concurrently on the cluster,
    # then poll each to completion.
    job_ids: Dict[str, str] = {}
    for seq in seqs:
        try:
            job_ids[seq] = _submit_job(seq, job_type, job_version, env, headers)
            if verbose:
                print(f"[esmfold] submitted {job_ids[seq]}  ({seq[:24]}{'...' if len(seq) > 24 else ''})", file=sys.stderr)
        except Exception as e:  # noqa: BLE001 — report per-sequence, keep going
            job_ids[seq] = ""
            if verbose:
                print(f"[esmfold] SUBMIT FAILED for {seq[:24]}...: {e}", file=sys.stderr)

    results: Dict[str, Any] = {}
    for seq, job_id in job_ids.items():
        if not job_id:
            results[seq] = {"error": "submission failed"}
            continue
        try:
            results[seq] = _poll_job(job_id, env, headers)
            if verbose:
                plddt = results[seq].get("pLDDT_score")
                print(f"[esmfold] DONE {job_id}  pLDDT={plddt}", file=sys.stderr)
        except Exception as e:  # noqa: BLE001
            results[seq] = {"error": str(e), "job_id": job_id}
            if verbose:
                print(f"[esmfold] FAILED {job_id}: {e}", file=sys.stderr)

    if single:
        return results[seqs[0]]
    return results


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def _read_sequences_file(path: str) -> "list[tuple[str | None, str]]":
    entries: list[tuple[str | None, str]] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            name: str | None = None
            seq = line
            for sep in (",", "\t"):
                if sep in line:
                    name, seq = (p.strip() for p in line.split(sep, 1))
                    break
            entries.append((name, seq))
    return entries


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Submit ESMFold / ESMFold2 jobs to Heimdall (VPN required).")
    parser.add_argument("sequences", nargs="*", help="One or more sequences to fold.")
    parser.add_argument("--file", "-f", help="File with one sequence per line (optionally `name,SEQUENCE`).")
    parser.add_argument("--model", "-m", default="esmfold", choices=VALID_MODELS, help="Default: esmfold.")
    parser.add_argument("--env", "-e", default="prod", help="Heimdall env. Default: prod.")
    parser.add_argument("--version", help="Pin a worker version (default: latest).")
    parser.add_argument("--json", help="Write all results as JSON to this path.")
    parser.add_argument("--out", help="Directory to download predicted PDB files into.")
    args = parser.parse_args(argv)

    names_by_seq: Dict[str, str] = {}
    seqs: List[str] = list(args.sequences)
    if args.file:
        for name, seq in _read_sequences_file(args.file):
            seqs.append(seq)
            if name:
                names_by_seq[seq] = name

    if not seqs:
        parser.error("Provide sequences as arguments or via --file.")

    results = fold(seqs, model=args.model, env=args.env, job_version=args.version)
    if isinstance(results, dict) and "sequence" in results:  # single-input shape
        results = {seqs[0]: results}

    # Summary to stdout.
    for seq in seqs:
        res = results[seq]
        label = names_by_seq.get(seq, seq[:30] + ("..." if len(seq) > 30 else ""))
        if "error" in res:
            print(f"{label}\tERROR\t{res['error']}")
        else:
            print(f"{label}\tpLDDT={res.get('pLDDT_score')}\t{res.get('file')}")

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(results, fh, indent=2)
        print(f"Wrote results JSON to {args.json}", file=sys.stderr)

    if args.out:
        import os
        os.makedirs(args.out, exist_ok=True)
        for seq in seqs:
            res = results[seq]
            url = res.get("file")
            if "error" in res or not url:
                continue
            name = names_by_seq.get(seq, res.get("sequence_name") or f"seq_{seqs.index(seq)}")
            try:
                pdb = requests.get(url, timeout=SUBMIT_TIMEOUT_SEC)
                pdb.raise_for_status()
                dest = os.path.join(args.out, f"{name}.pdb")
                with open(dest, "wb") as fh:
                    fh.write(pdb.content)
                print(f"Saved {dest}", file=sys.stderr)
            except Exception as e:  # noqa: BLE001
                print(f"Could not download PDB for {name}: {e}", file=sys.stderr)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

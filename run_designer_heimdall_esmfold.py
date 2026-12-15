#!/usr/bin/env python3
"""Run the VHH designer with ESMFold scoring served by the Heimdall GPU API.

The bundled designer (`vhh_designer/designer.py`) runs ESMFold locally through
`fair-esm`. On this machine torch is CPU-only, so local folding is impractically
slow for a full candidate panel. This wrapper leaves designer.py untouched and
instead monkeypatches its `ESMFoldPredictor` so structure prediction is fetched
from Heimdall (`esmfold_heimdall.fold`), with every candidate sequence folded
*concurrently* in one batch before scoring rather than one-at-a-time.

Everything downstream of the fold (per-residue pLDDT from B-factors, region
pLDDT, exposed-patch scoring) is unchanged — it all derives from the PDB text
that `fold()` returns, which we now get from Heimdall.

Usage: identical to designer.py, e.g.
    python run_designer_heimdall_esmfold.py \
        --sequence QVQL... --rules analysis/analysis_rules_v7.json \
        --archetypes analysis/analysis_vernier_archetypes_v7.json \
        --output-dir results/vhh_conversion_20260723_esmfold

Extra knobs (via env var):
    HEIMDALL_ESMFOLD_MODEL   "esmfold" (default) or "esmfold2"
    HEIMDALL_PDB_CACHE       dir for on-disk PDB cache (default results/heimdall_pdb_cache)
"""
from __future__ import annotations

import hashlib
import json
import importlib.util
import os
import sys

import requests

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

import esmfold_heimdall as EH  # noqa: E402

MODEL = os.environ.get("HEIMDALL_ESMFOLD_MODEL", "esmfold")
CACHE_DIR = os.environ.get("HEIMDALL_PDB_CACHE", os.path.join(ROOT, "results", "heimdall_pdb_cache"))
ENV = os.environ.get('HEIMDALL_ENV', 'prod')
_RESOLVED_VERSIONS = {}

def cache_config():
    endpoint = EH._base_url(ENV)
    version = os.environ.get('HEIMDALL_ESMFOLD_VERSION')
    if not version:
        key = (MODEL, ENV, endpoint)
        if key not in _RESOLVED_VERSIONS:
            _RESOLVED_VERSIONS[key] = EH.resolve_worker_version(f'protein.structure.{MODEL}', ENV)
        version = _RESOLVED_VERSIONS[key]
    return {'backend': 'heimdall', 'model': MODEL, 'version': version,
            'environment': ENV, 'endpoint': endpoint, 'settings': {}, 'seed': None}

def cache_key(sequence):
    return hashlib.sha256(json.dumps({'sequence': sequence, **cache_config()}, sort_keys=True).encode()).hexdigest()

EH.POLL_INTERVAL_SEC = int(os.environ.get("HEIMDALL_POLL_SEC", EH.POLL_INTERVAL_SEC))

# in-memory {sequence: pdb_text or None}
_PDB_CACHE: dict[str, str | None] = {}


def _load_designer():
    spec = importlib.util.spec_from_file_location(
        "designer", os.path.join(ROOT, "vhh_designer", "designer.py")
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules["designer"] = mod
    spec.loader.exec_module(mod)
    return mod


def _cache_path(seq: str) -> str:
    h = cache_key(seq)
    return os.path.join(CACHE_DIR, f"{h}.pdb")


def _download_pdb(url: str) -> str:
    r = requests.get(url, timeout=EH.SUBMIT_TIMEOUT_SEC)
    r.raise_for_status()
    return r.text


def prime_cache(sequences: list[str]) -> None:
    """Fold every not-yet-cached sequence via Heimdall in one concurrent batch."""
    # de-dupe, preserve order
    uniq = list(dict.fromkeys(sequences))

    todo = []
    for s in uniq:
        if cache_key(s) in _PDB_CACHE:
            continue
        p = _cache_path(s)
        if os.path.exists(p):
            with open(p) as fh:
                _PDB_CACHE[cache_key(s)] = fh.read() or None
        else:
            todo.append(s)

    if not todo:
        return

    print(f"[heimdall] folding {len(todo)} sequence(s) via {MODEL} "
          f"({len(uniq) - len(todo)} already cached)...", file=sys.stderr)
    results = EH.fold(todo, model=MODEL, env=ENV, job_version=cache_config()['version'], verbose=True)
    if not isinstance(results, dict):  # single-input shape guard
        results = {todo[0]: results}

    for seq in todo:
        res = results.get(seq)
        url = res.get("file") if isinstance(res, dict) else None
        if not url or (isinstance(res, dict) and "error" in res):
            print(f"[heimdall] no structure for {seq[:24]}...: "
                  f"{res.get('error') if isinstance(res, dict) else res}", file=sys.stderr)
            _PDB_CACHE[cache_key(seq)] = None
            continue
        try:
            pdb = _download_pdb(url)
            if not any(line.startswith('ATOM  ') for line in pdb.splitlines()):
                raise ValueError('Downloaded response contains no structure atoms')
            os.makedirs(CACHE_DIR, exist_ok=True)
            with open(_cache_path(seq) + '.json', 'w') as provenance:
                json.dump(cache_config(), provenance, indent=2)
            _PDB_CACHE[cache_key(seq)] = pdb
            with open(_cache_path(seq), "w") as fh:
                fh.write(pdb)
        except Exception as e:  # noqa: BLE001
            print(f"[heimdall] PDB download failed for {seq[:24]}...: {e}", file=sys.stderr)
            _PDB_CACHE[cache_key(seq)] = None


def install(designer):
    """Monkeypatch designer so ESMFold is served by Heimdall."""

    class HeimdallESMFold(designer.ESMFoldPredictor):
        """Same interface as the local predictor; PDBs come from Heimdall."""

        @classmethod
        def available(cls):
            return True

        def load(self):  # no local model to load
            return True

        def fold(self, sequence):
            if cache_key(sequence) not in _PDB_CACHE:
                prime_cache([sequence])  # fallback for anything not pre-primed
            return _PDB_CACHE.get(cache_key(sequence))

    designer.ESMFoldPredictor = HeimdallESMFold

    _orig_score = designer.CombinedScorer.score_candidates

    def score_candidates(self, candidates, cdr3_features, original_positions=None):
        if getattr(self, "use_esmfold", False) and candidates:
            seqs = [c.sequence for c in candidates]
            print(f"[heimdall] pre-folding {len(set(seqs))} unique candidate sequence(s) "
                  f"before scoring...", file=sys.stderr)
            prime_cache(seqs)
        return _orig_score(self, candidates, cdr3_features, original_positions)

    designer.CombinedScorer.score_candidates = score_candidates

    return designer


def main():
    designer = _load_designer()
    install(designer)
    designer.main()


if __name__ == "__main__":
    main()

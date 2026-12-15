"""Reproduce the NbFrame AHo/IMGT boundary audit on portable project examples.

This checks numbering only. It does not run, fit, or evaluate NbFrame.
"""
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path

from antpack import SingleChainAnnotator

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
INPUTS = [
    ROOT / "analysis/germline_relationships/results/visual_examples.json",
    ROOT / "analysis/germline_tab_handoff/germline_tab_data.json",
]
EXPECTED = {12: 12, 15: 15, 17: 17, 44: 42, 51: 49, 54: 52,
            56: 54, 85: 83, 103: 101, 107: 105}
STATES = {12: "SL", 15: "PA", 17: "D", 44: "FY", 51: "EQ",
          54: "FGLW", 56: "A", 85: "SA", 103: "VI", 107: "AN"}


def sequences(obj, path="root"):
    if isinstance(obj, dict):
        seq = obj.get("sequence")
        if isinstance(seq, str) and len(seq) >= 100 and set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"):
            yield seq, path
        for key, value in obj.items():
            yield from sequences(value, f"{path}.{key}")
    elif isinstance(obj, list):
        for index, value in enumerate(obj):
            yield from sequences(value, f"{path}[{index}]")


def main():
    examples = {}
    manifests = []
    for source in INPUTS:
        raw = source.read_bytes()
        manifests.append({"file": str(source.relative_to(ROOT)), "sha256": hashlib.sha256(raw).hexdigest()})
        # Only real worked-example sequences, not reference or illustrative constructs.
        obj = json.loads(raw)
        if source.name == "germline_tab_data.json":
            obj = {"worked_example": obj["worked_example"]}
        for seq, pointer in sequences(obj):
            examples.setdefault(seq, []).append({"file": str(source.relative_to(ROOT)), "pointer": pointer})
    annotators = {scheme: SingleChainAnnotator(chains=["H"], scheme=scheme) for scheme in ["imgt", "aho"]}
    records = []
    for seq, sources in examples.items():
        alignments = {scheme: annotator.analyze_seq(seq) for scheme, annotator in annotators.items()}
        assert all(len(a[0]) == len(seq) for a in alignments.values())
        mapping = {}
        for residue, imgt, aho in zip(seq, alignments["imgt"][0], alignments["aho"][0]):
            if str(aho) in {str(k) for k in EXPECTED}:
                mapping[str(aho)] = {"imgt": str(imgt), "aa": residue}
        checks = {str(aho): mapping.get(str(aho), {}).get("imgt") == str(imgt) for aho, imgt in EXPECTED.items()}
        assert all(checks.values()), (sources, mapping)
        records.append({"sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(), "length": len(seq),
                        "sources": sources, "mapping": mapping, "all_expected_mappings_match": all(checks.values())})
    with (OUT / "nbframe_feature_numbering.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["aho_position", "amino_acid", "imgt_position", "inside_imgt_cdr3", "examples_checked"])
        writer.writeheader()
        for aho, states in STATES.items():
            for aa in states:
                writer.writerow({"aho_position": aho, "amino_acid": aa, "imgt_position": EXPECTED[aho],
                                 "inside_imgt_cdr3": EXPECTED[aho] >= 105, "examples_checked": len(records)})
    result = {"date": "2026-11-27", "antpack_version": importlib.metadata.version("antpack"),
              "source": "https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/", "paper_table": 7,
              "inputs": manifests, "unique_examples": len(records), "feature_states": sum(map(len, STATES.values())),
              "unique_feature_sites": len(STATES), "imgt_outside_cdr3_states": 18, "imgt_outside_cdr3_sites": 9,
              "conclusion": "In every checked example, AHo107 maps to IMGT105, the first IMGT CDR3 residue. This is a boundary-definition difference, not a claim that the published conformation predictor is invalid.",
              "scope": "Portable real project examples only; not a full-repertoire mapping audit or model-performance benchmark.",
              "records": records}
    (OUT / "nbframe_numbering_audit.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ["unique_examples", "feature_states", "unique_feature_sites", "antpack_version"]}))


if __name__ == "__main__":
    main()

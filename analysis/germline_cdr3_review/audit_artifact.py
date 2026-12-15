"""Extract artifact references and audit relevant Kabat/IMGT coordinates.

Reads the supplied HTML as data. Does not execute its JavaScript or edit it.
"""
import csv
import hashlib
import importlib.metadata
import json
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path

from antpack import SingleChainAnnotator

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
ARTIFACT = Path('/Users/sasenefrem/Downloads/vhh_cdr3_determinants.html')
EXPECTED = {'37': '42', '44': '49', '45': '50', '47': '52',
            '50': '55', '71': '80', '94': '106'}


class References(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == 'a':
            url = dict(attrs).get('href', '')
            if url.startswith('https://pubmed.ncbi.nlm.nih.gov/'):
                self.links.append(url)


def main():
    raw = ARTIFACT.read_bytes()
    parser = References()
    parser.feed(raw.decode())
    inputs = [ROOT / 'analysis/germline_relationships/results/visual_examples.json',
              ROOT / 'analysis/germline_tab_handoff/germline_tab_data.json']
    examples = {}
    d = json.loads(inputs[0].read_text())
    for key in ['variants', 'loops', 'species_examples']:
        for row in d[key]:
            examples.setdefault(row['sequence'], []).append(f'{key}:{row["id"]}')
    d = json.loads(inputs[1].read_text())
    examples.setdefault(d['worked_example']['sequence'], []).append('worked_example')
    annotators = {s: SingleChainAnnotator(chains=['H'], scheme=s) for s in ['imgt', 'kabat']}
    rows = []
    for seq, origins in examples.items():
        numbering = {s: a.analyze_seq(seq)[0] for s, a in annotators.items()}
        assert all(len(v) == len(seq) for v in numbering.values())
        seen = set()
        for aa, imgt, kabat in zip(seq, numbering['imgt'], numbering['kabat']):
            if kabat in EXPECTED:
                assert imgt == EXPECTED[kabat], (origins, kabat, imgt)
                seen.add(kabat)
                rows.append({'sequence_sha256': hashlib.sha256(seq.encode()).hexdigest(),
                             'kabat_position': kabat, 'imgt_position': imgt, 'amino_acid': aa,
                             'inside_imgt_cdr3': int(imgt) >= 105, 'origins': ';'.join(origins)})
        assert seen == set(EXPECTED)
    with (OUT / 'artifact_numbering_audit.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = {'date': '2026-11-27', 'artifact': str(ARTIFACT),
               'artifact_sha256': hashlib.sha256(raw).hexdigest(), 'artifact_bytes': len(raw),
               'linked_pmids': sorted({u.rstrip('/').rsplit('/', 1)[-1] for u in parser.links}),
               'antpack_version': importlib.metadata.version('antpack'),
               'unique_examples': len(examples), 'mapping': EXPECTED,
               'passed_coordinate_comparisons': len(rows),
               'input_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
               'interpretation': 'Kabat94 is IMGT106 (CDR3 stem); Kabat71 is IMGT80 (framework). Mappings verified only on these examples, not every possible VHH.'}
    (OUT / 'artifact_review_provenance.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: summary[k] for k in ['unique_examples', 'passed_coordinate_comparisons', 'mapping']}))


if __name__ == '__main__':
    main()

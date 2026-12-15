"""Assemble the self-contained report and concise citable analysis narrative."""
import json,re,html,hashlib,shutil,importlib.metadata
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent;R=HERE/'results';D=ROOT/'data_library/derived/cdr3-neighbourhoods-v1'
def table(headers,rows):return '<table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>'for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(x)+'</td>'for x in row)+'</tr>'for row in rows)+'</tbody></table>'
text=(HERE/'report_template.html').read_text();ctx=pd.read_csv(R/'context_associations.csv');z=ctx.query("variant=='primary' and relation=='within' and distance==1")
metrics=['framework_identity','cdr1_identity','cdr2_identity'];names=['Framework','CDR1','CDR2'];rows=[]
for metric,name in zip(metrics,names):
    v=z[z.metric==metric].iloc[0];rows.append([name,f'+{v.effect:.1f} pp',f'{v.low:.1f} to {v.high:.1f}',int(v.programmes),f'{v.q_within_45:.6f}'])
text=text.replace('@@TABLE_context@@',table(['Region','Similarity surplus','95% interval','Programmes','Adjusted q'],rows))
audit=[['Full annotated inventory','38,509,428 full domains'],['Verified, nonempty CDRs used','38,502,148 (7,280 excluded)'],['Exact unique CDR3s','13,240,812; lengths 1–64'],['Inference panel','673,111 full domains; 354,355 unique CDR3s'],['Single-programme contexts','672,861 domains from 17 programmes'],['Detailed analysis minimum CDR3 length','8 aa; short loops remain in the full census'],['Bounded anchor contexts','455,382'],['Selected comparisons','956,771 across distances 0–4'],['Matched primary controls','843,860; failures excluded without relaxing strata'],['All full edges and both bucket assignments checked','114,066,237 edges; 13,240,812 nodes'],['Random-versus-random controls','57,344 comparisons; no detected surplus']]
text=text.replace('@@TABLE_audit@@',table(['Stage','Scope / result'],audit))
downloads=[('report.md','Narrative report','Findings, effect estimates, interpretation and limitations'),('full_bucket_counts_by_length.csv','Length and bucket counts','Full catalogue, all exact lengths'),('full_context_by_length_cut.json','Exact-CDR3 context diversity','Denominators for lengths ≥1/8/12/16'),('context_associations.csv','Context association results','Primary and four sensitivities; uncertainty and test families'),('restricted_context_associations.csv','Same ancestry / study / tetrad','Additional restricted comparisons'),('length_standardised_context.csv','Fixed length-mixture analysis','180 common programme × exact-length cells'),('position_conservation.csv','All numbered-site results','575 position-by-distance tests'),('substitution_property_associations.csv','Biochemical exchange models','48 property tests per sensitivity'),('specific_exchange_associations.csv','Specific exchange tests','Context length, charge and cysteine outcomes'),('top_exact_residue_associations.csv','Top residue-state screen rows','None survives correction; full results in Parquet'),('severity_associations.csv','Conservative vs dissimilar exchanges','Adjusted coefficients and uncertainty'),('negative_controls.csv','Negative control results','Independent random-versus-random pairing'),('alignment_examples.json','Interactive example data','Full sequences, IDs, annotations and loop alignments'),('alignment_examples.fasta','Example sequences in FASTA','Connect examples to existing sequence provenance'),('verification.json','Scientific verification','Brute-force, weighting, orientation and exhaustive graph checks'),('manifest.json','File manifest','Input/output sizes, code hashes and versions')]
for name,label,description in [('nodes.parquet','Every distinct CDR3','Node ID, length and distinct context counts'),('full_edges_r2.parquet','Every one/two-residue edge','114,066,237 exact neighbours and BLOSUM penalty'),('bucket_assignments.parquet','Every radius-1/2 bucket membership','Centre ID and verified distance for each loop'),('exact_context_diversity.parquet','All exact-loop background diversity','Framework and CDR1/2 length ranges'),('cdr3_study_coverage.parquet','All original-study coverage','Study/programme counts for exact loops'),('exact_residue_associations.parquet','Complete residue-state screen','383,264 primary/provider results'),('catalogue.duckdb','Queryable catalogue','Local views over portable Parquet data')]:downloads.append((str((D/name).relative_to(ROOT)),label,description))
dl=[]
for path,label,description in downloads:
    f=ROOT/path if path.startswith('data_library/')else R/path
    href=f.as_uri() if path.startswith('data_library/')else path
    dl.append([f'<a href="{html.escape(href,quote=True)}">{html.escape(label)}</a>',html.escape(description)])
text=text.replace('@@TABLE_downloads@@',table(['File','Contents'],dl))
for name in ['context_summary','catalogue','loop_lengths','exact_lengths','position_map','substitution_tests']:
    svg=(R/'figures'/f'{name}.svg').read_text();svg=svg[svg.index('<svg'):];svg=re.sub(r'(<svg\b)',f'\\1 role="img" aria-label="{name.replace("_"," ")}"',svg,count=1)
    # Matplotlib IDs must be unique when multiple figures share one DOM.
    ids=re.findall(r'\bid="([^"]+)"',svg)
    for old in sorted(set(ids),key=len,reverse=True):svg=svg.replace(f'id="{old}"',f'id="{name}_{old}"').replace(f'#{old}"',f'#{name}_{old}"').replace(f'#{old})',f'#{name}_{old})')
    text=text.replace('@@FIG_'+name+'@@',svg)
positions=json.loads(pd.read_csv(R/'position_conservation.csv').to_json(orient='records'));data={'examples':json.loads((R/'alignment_examples.json').read_text()),'positions':positions}
text=text.replace('@@DATA@@',json.dumps(data,separators=(',',':'),allow_nan=False).replace('</','<\\/'))
assert '@@' not in text
(R/'report.html').write_text(text)

report='''# Fixed-length CDR3 neighbourhoods and sequence context

28 November 2026. Exploratory repository analysis, all hallmark families.

## Main conclusion

Very similar CDR3s occur in much more similar frameworks, CDR1s and CDR2s than matched distant CDR3s. This holds within the same inferred ancestry and study, and after also holding the tetrad fixed. It is much weaker across registered source programmes. A universal or reproducible substitution-specific compensation rule was not established.

This is observational sequence evidence. Pairwise differences are not known evolutionary events; inferred ancestry and near-CDR3 components do not replace validated germline genotypes or clone identities. No model scores or rules were added to the designer.

## Catalogue and scope

- 38,502,148 verified full domains out of 38,509,428 annotated domains; 7,280 excluded for inconsistent numbering or empty CDR annotations.
- 13,240,812 distinct CDR3 sequences, all exact lengths retained (1–64 aa).
- 10,455,141 same-length pairs differ by one residue; 103,611,096 by two. The complete 114,066,237-edge graph was checked for exact length, Hamming count and BLOSUM scoring.
- 9,166,002 greedy radius-1 buckets and 7,020,307 radius-2 buckets. A member is within the stated radius of its centre; two members can differ by twice that radius. These are not globally optimal partitions, germlines, structural families, or verified clones.
- Detailed study-balanced inference: 673,111 full domains, 354,355 unique CDR3s; exact neighbour search through four differences. 455,382 bounded context representatives produce 956,771 directed neighbour comparisons. CDR3 length ≥8 for inference; short loops remain in the full census.

Lower BLOSUM62 substitution penalties rank before higher penalties within an equal difference count. This is evolutionary substitution similarity, not folding energy or proof of biochemical tolerance. All full-domain contexts remain in the census; no single representative replaces exact-loop diversity.

## Main effect sizes

At one CDR3 difference, versus a control with at least five differences and the same target-study, exact length, inferred V/J tie sets and species:

| Outcome | Within-programme surplus | 95% interval | Adjusted q |
|---|---:|---:|---:|
'''
for row in rows:report+='| '+' | '.join(str(t)for t in [row[0],row[1],row[2],row[4]])+' |\n'
report+='''
Effects are percentage points. For CDR1 the corresponding means are 73.0% and 40.0%; for CDR2, 76.9% and 39.7%. Loop similarity is normalized unit-cost edit similarity and includes indels. Framework similarity is identity at shared nonmissing IMGT base positions.

With exact same-study and same-inferred-V/J restrictions, the one-difference surplus remains +12.3 pp framework, +38.3 pp CDR1 and +42.5 pp CDR2. Holding the tetrad fixed in the anchor, neighbour **and control** gives +10.5, +36.5 and +41.0 pp, respectively (13 programmes; all three q≈0.000478). Thus the signal is not wholly explained by those measured labels. Residual lineage/selection/library confounding remains. Holding CDR1 and CDR2 lengths fixed in anchor, neighbour and control, along with study and inferred V/J, still gives +11.9 pp framework, +37.7 pp CDR1 and +42.1 pp CDR2 (13 programmes; all three q≈0.000423). Thus differing loop lengths do not account for the sequence-similarity signal.

Across programmes, the primary one-difference surpluses are +3.6 pp framework (descriptive interval 0.1–11.9), +11.7 pp CDR1 (2.6–28.9) and +10.0 pp CDR2 (−1.7–35.6), supported by eight programmes. These are different populations/support from within-programme comparisons, not a formal estimate of a study effect. Provider-gene sensitivity uses a smaller, different subset and has larger cross-programme effects. Do not generalise that all cross-study associations disappear.

## CDR1/2 lengths are not determined by exact CDR3

Among 2,785,310 repeated exact-CDR3 groups with CDR3 length ≥8, 217,745 (7.8%) have multiple CDR1 lengths and 441,551 (15.9%) have multiple CDR2 lengths. 53.5% vary in CDR1 sequence, 49.1% in CDR2 sequence and 38.4% in tetrad. 97.0% vary in exact framework string, which may be just one residue. These observed sequences are not all experimentally validated folding molecules.

The interactive report shows FERG sequences with the identical 20-aa CDR3 `AADPRSTVCYDFPAMFGYTY`, the same study and inferred IGHV3S65*01 V proxy, but CDR2 strings `ISSSSGGIT` and `ISSSGGSE` (9 vs 8 aa). This illustrates why CDR1/2 gaps must be preserved; it does not prove a tolerance mechanism.

Using an identical mix of 180 programme × exact-length cells across distances 0–4, the main trends persist. For identical CDR3s, CDR1 lengths match in 93.8% of pairs vs 85.2% of controls; CDR2 lengths match in 84.6% vs 67.5%. At four differences the respective figures are 90.4% vs 85.7%, and 80.9% vs 70.5%. These are component/programme-balanced descriptive estimates.

## Positions and specific exchanges

Among well-supported positions at one CDR3 difference, the largest excess matching appears at IMGT64 (+50.3 pp), 58 (+47.6), 59 (+46.3), 36 (+42.3), 57 (+41.9), 38 (+41.0) and 66 (+40.0). These are context-conservation associations; this is **not** a physical contact map or proof of particular compensatory pairs. Gappy positions with fewer than five supported programmes are not promoted as confirmed hits.

The single-substitution analysis retained 89,078 matched comparisons (80,668 distinct loop pairs; 16,710 near-CDR3 components; 15 programmes). 3,038 comparisons have unchanged framework, CDR1 and CDR2. Six biochemical changes were jointly tested against eight context outcomes; specific AA exchanges were also tested by loop region and residue state:

| Primary family | Tests | Pass FDR <0.05 | Minimum q |
|---|---:|---:|---:|
| Biochemical-property associations | 48 | 0 | 0.799 |
| Specific exchange/region and context properties | 2,688 | 0 | 1.000 |
| Specific exchange/region and residue/gap states | 263,900 | 0 | 1.000 |
| Biochemical severity and magnitude of context change | 8 | 0 | 0.554 |

Provider-label, donor-restricted and synthetic-source-exclusion sensitivities do not rescue a significant property rule. Low independent-source counts and extensive multiplicity limit power; no detected association is not evidence of no structural coupling. Pooling can also obscure rare, architecture-specific effects.

## Controls and verification

- Primary, provider and exact-loop-balanced nulls passed complete matching checks for study, species, ancestry and exact CDR3 length; every control differs by at least five residues.
- A separate random-versus-random control with 57,344 comparisons gives framework/CDR1/CDR2 surpluses of −0.024/+0.092/+0.033 pp; all five negative-control q values exceed 0.91.
- Native indexed neighbour search equals independent brute force at radii 1–4, with no duplicate edges. Every full-catalogue edge and every bucket assignment at both radii was independently verified.
- All 956,771 selected Hamming distances were checked. Only 6/560,527 distinct selected directed loop pairs prefer a gapped BLOSUM alignment; excluding them leaves the main estimates unchanged.
- Independently reconstructed programme means, BH corrections, weighted fixed effects and pair-orientation invariance passed verification.
- Exact-loop-balanced nulls, excluding CeVICA and length-mixture standardisation preserve the main within-programme signature.

## Germline and source limitations

The V control is a tied protein-distance proxy using 73 references and 80 framework positions; J uses six reference tails at 10 positions. CDR3 is excluded. V ties occur in 224,081 panel domains; J ties in 596,688. Protein data cannot resolve synonymous alleles or definitively reconstruct inherited genotypes. Alpaca-oriented references are incomplete for some species. Inferring ancestry from framework outcomes can overcontrol site associations as well as leave residual confounding. Provider V/J labels are themselves annotations, not donor genotyping.

Original study links, source labels and sequence IDs are retained. Hanke and Wang/Zhang related accessions are merged; additional source overlap remains possible. Only 7,693 of 12,982,145 length-≥8 CDR3s (0.059%) occur in more than one recorded programme. Missing source metadata limits this estimate. Near-loop components are uncertainty blocks, not validated clones. Same-donor labels do not establish clonality. The data may contain synthetic/engineered sequences, errors and nonfunctional variants.

Within-programme uncertainty is based on programme means (≥20 components/programme, ≥5 programmes), using the more conservative of t and exact score-sign-flip checks. BH correction spans each complete stated family. Across-programme intervals resample programme nodes and are descriptive; there is no independent-edge p-value claim. All 95% intervals are nominal, not simultaneous.

## Next analysis priorities

1. Recover clone-resolved nucleotide lineages and high-confidence donor-specific V/J assignments from original reads. Re-run these within-lineage differences with mutation opportunity and sampling depth accounted for.
2. Lock a small set of structure-derived contact hypotheses, including stem–framework and cysteine-linked contacts. Test the corresponding sequence pairs with a held-out programme and architecture strata, reducing indiscriminate multiplicity.
3. Use same-rest one-residue pairs and near-loop/different-context pairs as a matched modelling benchmark. Predictive scores are secondary hypotheses until validated against experimental structures and measured folding/expression.
4. For causal compensation, use factorial wet-lab swaps: both CDR3 states × both context states across multiple independent scaffolds. A reproducible interaction in expression/stability/folding would address what this observational analysis cannot.

## Methods references

- [Henikoff & Henikoff, 1992](https://doi.org/10.1073/pnas.89.22.10915): BLOSUM scoring.
- [Biopython official pairwise alignment documentation](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html): alignment scoring and gaps.

Open `report.html` for the six figures, 28 length-specific sequence explorers and four curated contrasts. The complete data catalogue is under `data_library/derived/cdr3-neighbourhoods-v1/`; code and reproduction instructions are one directory above this report. The design application remains unchanged.
'''
(R/'report.md').write_text(report)
manifest={'completed_date':'2026-11-28','analysis':'fixed-length CDR3 neighbourhoods','source_inventory':'data_library/derived/crossdb-v1/sequences.parquet','source_annotations':'data_library/derived/hallmark-v1/annotations/*.parquet','source_studies':'data_library/derived/crossdb-v1/sequence_studies.parquet','panel_origin':'data_library/derived/cdr3-prediction-v1/','versions':{k:importlib.metadata.version(k)for k in ['numpy','pandas','scipy','duckdb','pyarrow','biopython','matplotlib','antpack']},'scripts':{},'derived_files':[],'free_disk_GiB':round(shutil.disk_usage(D).free/2**30,1)}
for f in sorted(HERE.iterdir()):
    if f.is_file():manifest['scripts'][f.name]=hashlib.sha256(f.read_bytes()).hexdigest()
for f in sorted(D.glob('*')):
    if f.is_file():manifest['derived_files'].append({'path':str(f.relative_to(ROOT)),'bytes':f.stat().st_size})
manifest['derived_total_bytes']=sum(x['bytes']for x in manifest['derived_files']);(R/'manifest.json').write_text(json.dumps(manifest,indent=2))
print(f'Built {R / "report.html"} ({len(text):,} characters) and narrative report',flush=True)

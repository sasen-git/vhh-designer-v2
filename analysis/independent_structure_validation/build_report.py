"""Offline report with embedded, rotatable, framework-aligned Cα coordinates."""
from common import *
import html
cases=json.loads((I/'cases.json').read_text())['cases'];coordinates=json.loads((D/'selected_coordinates.json').read_text());contacts=json.loads((D/'selected_contacts.json').read_text());panel=pd.read_csv(R/'experimental_panel.csv').fillna('');panelmap=panel.set_index('id').to_dict('index');cal=pd.read_csv(R/'calibration_audited.csv').fillna('');overlap=pd.read_csv(R/'overlap_combined.csv').fillna('').set_index('id').to_dict('index');models=pd.read_csv(R/'model_geometry.csv').fillna('');comp=pd.read_csv(R/'model_comparison.csv').fillna('').set_index('id').to_dict('index');payload=[]
for c in cases:
 cid=c['id'];names=['NanoBodyBuilder2','IgFold']+(['Experimental']if cid+'_Experimental'in coordinates else[]);base=coordinates[cid+'_'+names[-1]]if names[-1]=='Experimental'else coordinates[cid+'_NanoBodyBuilder2'];bm={x['position']:np.array(x['xyz'])for x in base};aligned={}
 center=np.mean([x['xyz']for x in base],axis=0)
 for name in names:
  trace=coordinates[cid+'_'+name];tm={x['position']:np.array(x['xyz'])for x in trace};keys=[p for p in tm if p in bm and region(p)=='framework'];x=np.array([tm[p]for p in keys]);y=np.array([bm[p]for p in keys]);mx=x.mean(0);my=y.mean(0);u,s,vt=np.linalg.svd((x-mx).T@(y-my));rot=u@np.diag([1,1,np.linalg.det(u@vt)])@vt;aligned[name]=[{**r,'xyz':np.round((np.array(r['xyz'])-mx)@rot+my-center,4).tolist()}for r in trace]
 payload.append({**c,'panel':panelmap.get(cid,{}),'overlap':overlap[cid],'comparison':comp[cid],'calibration':cal[cal.id==cid].to_dict('records'),'models':models[models.id==cid].to_dict('records'),'traces':aligned,'contacts':{name:contacts.get(cid+'_'+name,[])for name in names}})
summary=json.loads((R/'summary.json').read_text());data={'cases':payload,'summary':summary,'panel':panel.to_dict('records'),'pairs':pd.read_csv(R/'experimental_pairs.csv').fillna('').to_dict('records')};(R/'report_data.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False))
template=(HERE/'report_template.html.in').read_text();(R/'report.html').write_text(template.replace('__DATA__',json.dumps(data,separators=(',',':'),allow_nan=False).replace('</','<\\/')))
md='''# VHH independent predictor validation

**Decision: keep expanded prediction and designer scoring on hold.** The second predictor is complete, but the available independent structural calibration is small and exposes substantial CDR3 errors. New wet-lab validation has not happened.

9G13 was excluded from the active analysis because the authors identify the source VHH as originating from a synthetic humanized library. Historical files are retained with an explicit exclusion record. This is not a claim that all other benchmark constructs are natural or fully provenance-audited.

## What changed

- Frozen scope: 157 distinct VHHs, comprising 114 repertoire sequences and 43 experimental reference sequences. Four native models per predictor were retained; no new sequence panel was predicted.
- IgFold 1.0.1 was run locally on all 157; native ranking selected each representative without reference coordinates. NanoBodyBuilder2 native predictions were reused. Both models received an isolated heavy-chain sequence and no experimental template. Native processing differs; no optional external refinement was added.
- Comparisons use identical N, Cα, C, O and non-glycine Cβ atoms because native IgFold lacks the remaining side chains. The primary endpoint is CDR3 Cα RMSD after framework alignment. Experimental contact comparisons mask both structures to the same observed atom keys. This contact definition differs from the previous all-heavy-atom analysis, so the category percentages are not directly interchangeable.

## Training-overlap audit

IgFold's public SAbDab and AlphaFold/OAS training archives yielded 38,648 unique numbered heavy domains. The conservative NanoBodyBuilder2 pool contains 662 unique domains recovered from 1,015 of 1,016 author-listed training/validation PDB entries. NBB2 chain sequences were reconstructed from current public PDB/SAbDab entries; this is not a certified original chain-level training dump. Train and validation membership cannot be separated. The unresolved PDB 7JOO has many unknown residues. A further 71 IgFold heavy sequences failed reliable numbering; their raw sequences were retained for exact/substring checks. AntiBERTy's large language-model pretraining corpus was not exhaustively audited.

For the 43 experimental references, direct/exact overlap was detected for 29 in the NBB2 pool and 20 in the IgFold pool. Exact full-domain, exact framework, exact CDR3, PDB membership and nearest domain/CDR3 sequences are reported separately. Similarity is 1 − unit-cost global Levenshtein distance / longer sequence length. A close hit is ≥90% domain similarity or ≥80% CDR3 similarity. These are screening thresholds, not a mathematical guarantee of independence.

Using the same combined-overlap tiers for both methods leaves 29 direct/exact cases, five close relatives, and **nine with no close hit detected in either pool**, spanning only five exact frameworks. Those nine were released from 2022-11-23 to 2026-09-09. Dates do not substitute for homology checks. No close hit detected does not mean proven unseen.

| Same evaluation subset | n | NBB2 median CDR3 error | IgFold median CDR3 error |
|---|---:|---:|---:|
| All selected references | 43 | 0.57 Å | 2.03 Å |
| Direct/exact overlap with either method | 29 | 0.48 Å | 1.88 Å |
| Close relative of either training pool | 5 | 0.96 Å | 1.96 Å |
| No close hit detected in either | 9 | 5.46 Å | 7.32 Å |

Both models recover CDR3 within 2 Å for only 2/9 of the screened subset. The mean paired error difference, giving each framework equal weight, is −0.13 Å for NBB2 minus IgFold; a descriptive framework bootstrap gives a 95% interval of −0.95 to +0.42 Å. This does not establish a reliable winner. The sample is selected, small and compositionally different across overlap tiers; the change in performance cannot be attributed solely to memorization.

Broad midpoint-contact accuracy is 7/9 for NBB2 and 8/9 for IgFold in those nine cases, but seven are detached. A rule that always says detached already scores 7/9. This category can therefore be right while the detailed loop shape is very wrong. It is not a formal kink/extended-loop classifier or a stability predictor. Thresholds from 4 to 5 Å and continuous contact/error measures are provided.

References can be antigen-bound and affected by assembly or crystal context, while predictions are isolated-chain models. Antigen annotations and PDB links are retained. Different experimental conditions, unresolved engineering histories and pretraining gaps remain limitations.

## Repertoire comparisons

The methods agree on the coarse midpoint category for 85/114 sequences (74.6%). Their median between-model CDR3 RMSD is 2.63 Å. Within the 18 exact-framework backgrounds, agreement on whether a matched pair is within 2 Å is 68.5% across 372 dependent comparisons. Mean within-framework adjusted Rand agreement for complete-linkage shape buckets at 2 Å is 0.28. Thus a structural bucket is not yet a sufficiently stable label for downstream association discovery.

These are descriptive model agreements, not experimentally validated findings. Multiple model members, residues and related pairs do not count as independent observations. The repertoire panel has 110 no-close-hit cases and four close relatives under the combined supervision audit, but no measured structures.

## Experimental handoff

`experimental_panel.csv` and `core12.fasta` define a 12-sequence core: five matched pairs and a published R303 disulfide-removal control pair. `expanded20.fasta` adds four independent framework backgrounds to meet the 20-sequence minimum of certain production/developability services. The controls include an engineered mutant intentionally and are not counted as new natural patterns.

The strongest selected contrasts are P01 (same framework/CDR2, length 17: predicted within-pair differences 2.06 versus 11.37 Å), P04 (identical everywhere outside CDR3, length 19: both predict a substantial difference), and P02 (same framework/CDR2, length 21: both predict almost unchanged shape). These hypotheses still require measurement and do not identify causal substitutions.

Tamarind authentication is now working, but the account reports no wet-lab access. Request access at https://app.tamarind.bio/app/assays. The local order draft has not been validated, quoted, transmitted to a lab or ordered. Lab acceptance, pricing, format/replicate details and direct structural measurements are pending. See `EXPERIMENTAL_PLAN.md` for the concrete panel, controls, endpoints and progression criteria. Thermal stability alone cannot validate CDR3 contact geometry.

## Primary sources

- IgFold methods and AntiBERTy pretraining: https://www.nature.com/articles/s41467-023-38063-x
- IgFold published training archives: https://zenodo.org/records/7820263
- NanoBodyBuilder2 / ImmuneBuilder: https://www.nature.com/articles/s42003-023-04927-7
- Author NBB2 split manifest: https://github.com/oxpig/ImmuneBuilder/blob/main/data/nanobody_data.csv
- Synthetic H3-2 library provenance: https://pmc.ncbi.nlm.nih.gov/articles/PMC11713117/
- 9G13 associated study: https://www.nature.com/articles/s41467-025-58383-4
- R303 disulfide-removal control: https://pmc.ncbi.nlm.nih.gov/articles/PMC7096713/
- nanoDSF assay description: https://docs.adaptyvbio.com/docs/experiment-types/thermostability

All sequence and coordinate identifiers, training archive checksums, model weight hashes, mappings, source dates, raw metrics and the frozen selection are retained locally. No designer score or broad structure-prediction rollout has been added.
'''
(R/'report.md').write_text(md);log('Built offline report and written interpretation')

"""Curated interpretation of archived reports; numerical sources accompany every card."""
import re
S='sources/analysis/'
paths={
'review':S+'germline_cdr3_review/COHESIVE_RESEARCH_PLAN.md',
'artifact':S+'germline_cdr3_review/ARTIFACT_REVIEW.md',
'batch':S+'germline_batch1/results/REPORT.md',
'neighbours':S+'cdr3_neighbourhoods/results/report.md',
'drivers':S+'cdr3_coupling_drivers/REPORT.md',
'identical':S+'identical_framework_cdr3/results/report.md',
'independent':S+'independent_structure_validation/results/report.md',
'scaffold':S+'scaffold_conditioned_cdr3/results/report.md',
'methods':S+'cdr3_method_review_20261128/REPORT.md',
'benchmark':S+'vhh_model_benchmark_20261128/results/REPORT.md',
'followup':S+'compatibility_followup_20261130/RESEARCH_AND_METHODS.md',
'pilot':S+'contact_cycle_57_110_20261130/EXPERIMENT_PLAN.md'}

literature=[
dict(id='zhang2025',title='VHH length, germline, residue and contact associations',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC12394203/',scope='Broad length/contact and IMGT52/C55 patterns precede this project.',access='Primary full-text review in prior analysis'),
dict(id='dizicheh2023',title='Germline-associated CDR3 conformation and base geometry',url='https://www.nature.com/articles/s42003-023-05241-y.pdf',scope='Base geometry and broader loop trajectory can disagree; map numbering.',access='Primary paper reviewed previously'),
dict(id='kunz2017',title='Species/background-dependent VHH stability and contacts',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC5548252/',scope='Stability effects depend on background; sequence signatures are not universal design rules.',access='Primary full text'),
dict(id='mendoza2020',title='R303 extra-disulfide removal',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC7096713/',scope='An intervention can reduce thermal stability/refolding while preserving a similar crystal fold.',access='Primary full text'),
dict(id='akazawa2026',title='Replacing an FR2–CDR3 cysteine pair with aliphatic residues',url='https://pubmed.ncbi.nlm.nih.gov/42448421/',scope='One VHH system; accessible abstract supports context-dependent alternatives to the bond, not universal rescue.',access='Abstract assessed; complete assay tables not audited'),
dict(id='fanning2014',title='Metal-dependent conformational switching',url='https://pubmed.ncbi.nlm.nih.gov/25143596/',scope='4POY/4PPT have ligand/state differences; their contrast does not isolate one substitution.',access='Primary study and deposit review'),
dict(id='vatt2020',title='VHH local backbone states using Protein Blocks',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC7061911/',scope='Methodological starting point; Protein Block analysis has not been executed in the new batch.',access='Primary full text'),
dict(id='kuroda',title='CDR3 structural classes and subclasses',url='https://link.springer.com/protocol/10.1007/978-1-0716-2609-2_2',scope='Three broad classes/eight subclasses; boundaries differ from IMGT.',access='Primary chapter reviewed in literature synthesis'),
dict(id='vdk2019',title='Framework–loop information analysis',url='https://academic.oup.com/peds/article/32/3/109/5571587',scope='Light-chain method inspiration, not directly validated VHH rules.',access='Primary paper reviewed in synthesis'),
dict(id='ali2026',title='NbFrame / NbForge preprint',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC13119344/',scope='Conformation/disulfide priors and structural prediction; not independent validation of learned biological rules.',access='Preprint, not peer reviewed in project review'),
dict(id='evolvex',title='EvolveX engineered VHH study',url='https://www.sciencedirect.com/science/article/pii/S0969212625004915',scope='9EZU is engineered and related to Nb119, not independent natural convergence.',access='Publication/deposition provenance reviewed'),
dict(id='nb119',title='Nb119 complexes with VSIG4/Vsig4',url='https://pubmed.ncbi.nlm.nih.gov/27889311/',scope='5IMK/L/M/O are one parent sequence/publication under human/mouse antigen contexts.',access='Primary paper and archived coordinates'),
dict(id='igdiscover',title='Individualized germline inference',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC5187446/',scope='Requires suitable donor repertoires and validation; not run in this batch.',access='Primary paper'),
dict(id='partis',title='Germline inference with partis',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC6675132/',scope='Alternative inference framework; compare with donor truth rather than choose the strongest association.',access='Primary paper'),
dict(id='cycle',title='Experimental double-mutant cycle example',url='https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0021624',scope='A free-energy interaction requires appropriate thermodynamic measurements; Tm interaction is different.',access='Primary experimental study'),
dict(id='its',title='ITsFlexible',url='https://www.nature.com/articles/s42256-025-01131-6',scope='Flexibility classification, not coordinate generation or a calibrated VHH probability.',access='Primary paper and official implementation'),
dict(id='h3opt',title='H3-OPT',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC11208048/',scope='131-target reported evaluation included 12 nanobodies; prospective examples did not establish rescue of distinct difficult VHH loops.',access='Primary paper and code reviewed; not run'),
dict(id='igfold',title='IgFold',url='https://www.nature.com/articles/s41467-023-38063-x',scope='Structure prediction and published supervision; pretraining exposure remains incomplete.',access='Primary paper and training archives'),
dict(id='nbb2',title='ImmuneBuilder / NanoBodyBuilder2',url='https://www.nature.com/articles/s42003-023-04927-7',scope='Structure predictor and split manifest; recovered sequences are not a certified original chain-level dump.',access='Primary paper and author data'),
dict(id='boltz',title='Boltz-2 implementation',url='https://github.com/jwohlwend/boltz',scope='Template/restraint support does not guarantee a frozen scaffold; current benchmark was sequence-only.',access='Official implementation reviewed'),
dict(id='protenix',title='Protenix implementation and checkpoints',url='https://github.com/bytedance/Protenix',scope='Checkpoint-specific cutoffs and provenance matter; retain exact stored run metadata.',access='Official implementation reviewed'),
]

experiments=[]
def E(id,title,branch,origin,status,evidence,question,why,comparison,result,limit,assets,positions,chart,next,refs,lit=(),animation=None,model=None):
    def readable(s):
        if s is None:return s
        s=re.sub(r'(?<=[a-z])(?=\d)', ' ', s)
        s=re.sub(r'(?<=\d)(?=[a-z])', ' ', s)
        s=re.sub(r'(?<=[,;])(?=[A-Za-z0-9])', ' ', s)
        return s
    title,question,why,comparison,result,limit,chart,next,animation,model=map(readable,[title,question,why,comparison,result,limit,chart,next,animation,model])
    experiments.append(dict(id=id,title=title,branch=branch,origin=origin,status=status,evidence_type=evidence,question=question,why=why,comparison=comparison,result=result,limit=limit,asset_ids=assets,positions_IMGT=list(map(str,positions)),visual=dict(model=model or ('Use '+', '.join(assets)+'; highlight the specified IMGT positions and keep the annotated sequence visible. The example illustrates location, not the population denominator.' if assets else 'Use the sequence/domain schematic; no measured structure exists for this population summary. Do not invent a representative fold.'),chart=chart,animation=animation or 'Question → highlight tested segments → reveal comparison → reveal result. Keep coordinates fixed unless switching between separately identified measured/predicted structures.'),next=next,sources=[paths.get(r,r) for r in refs],literature_ids=list(lit),novelty='Not established; project-led does not mean proven novel.'))

E('L01','Why compare scaffold, ancestry and CDR3?','ancestry','literature','prior_evidence','published observational literature',
'Do inherited scaffold differences help explain loop length and geometry?',
'The broad association already exists in literature, so we need to test what remains after ancestry and study controls.',
'Published length/contact and germline/conformation analyses; the supplied review reconciles definitions and numbering.',
'Germline-associated conformation, length-related residue frequencies and framework contacts are established starting points. No universal exact-length rule follows.',
'Do not badge broad length/contact or G52 enrichment as a new discovery. Study populations and numbering differ.',
['2P45_B','7ON5_A'],[42,49,50,52,55,62,66,80],
'Small evidence ladder: inherited association → controlled residual association → perturbation → transfer. Only mark the achieved steps.',
'Audit assignments before testing specific residues.', ['review','followup'],['zhang2025','dizicheh2023'])

E('L02','An extra bond can matter without changing the coarse fold','cysteines','literature','prior_evidence','published wet-lab intervention',
'Does preserving a similar shape imply preserved stability?',
'A contact or bond can change thermodynamics without visibly changing the crystal fold.',
'Published R303 disulfide removal and separate context-dependent disulfide studies.',
'R303 loses thermal stability/refolding despite a similar measured fold. Other published systems motivate noncovalent alternatives.',
'These assays were performed by the cited authors, not by this project; the 5IVN asset below is a different, illustrative bond, not R303.',
['5IVN_A'],[55,110],
'Evidence diagram: shape, thermal stability, refolding and binding as separate readouts; no invented quantitative bars for unread assay tables.',
'Test an actually observed bond with a controlled removal cycle.', ['identical','artifact','followup'],['mendoza2020','kunz2017','akazawa2026'],model='Use 5IVN C55–C110 only as a labeled geometric example. Display the R303 literature result separately; do not put R303 assay values on the 5IVN molecule.')

E('L03','More detailed loop shapes are a useful next layer','architecture','literature','prior_evidence','published methods and classification',
'Are coarse “folded back” and “extended” bins hiding different mechanisms?',
'A base kink, midpoint contact, whole-loop reach and local backbone motifs are distinct properties.',
'Published shape subclasses and Protein Blocks; framework–loop information methods from a different antibody domain.',
'These provide testable methods for architecture-stratified analyses; they are not new project results.',
'Protein Blocks and the proposed architecture-gated hidden-loop length model have not yet been run.',
['7ON5_A','5IVN_A'],[104,115,116,117,118],
'Separate axes for base angle, midpoint contact and reach; avoid one combined architecture score.',
'Measure the available base and midpoint geometry first.', ['review','artifact'],['dizicheh2023','vatt2020','kuroda','vdk2019'])

E('E01','Germline labels become less certain when tested sites are hidden','ancestry','project','completed_descriptive','sequence annotation audit',
'Are we testing a residue independently, or reusing that residue to assign ancestry?',
'An assignment can depend on the very site whose association is being tested.',
'353,493 exact-CDR3 representatives, 73 references; compare framework nearest-reference calls before/after masking tested framework sites. IMGT62 was already excluded because it is CDR2.',
'Unique nearest calls drop from 68.5% to 51.4%; 190,343 best-reference tie sets change. Provider V/J metadata were recovered for 270,732 rows; only 128,425 have consistent calls with both reference species matching the organism.',
'Nearest reference and provider call are proxies, not donor genotypes. Ties are retained; protein data miss synonymous variation. Components reduce redundancy but are not verified clones.',
['5IVN_A'],[42,52,55,66,80],
'Before/after bars 68.5% and 51.4%, with common denominator 353,493; a separate provenance funnel rather than mixing denominators.',
'Compare masked, provider and nucleotide-based controls on overlapping rows.', ['batch'],animation='Mask the five framework sites on a fixed sequence; split the assignment badge into several tied possibilities rather than animating a gene mutation.')

E('E02','Initial residue screen nominated G52, D62 and R80','ancestry','both','historical_superseded','controlled retrospective association',
'Which of 42/52/55/62/66/80 associates with CDR3 length?',
'These sites were prioritized from prior project signals, reference differences and literature.',
'24 planned contrast × endpoint tests; length comparisons use source/species/tied ancestry strata and near-CDR3 representatives.',
'Initial G52−L52: +3.81 aa [2.19,5.43], BH q=.0117, BY q=.0442. D62−G62 +0.56 and R80−S80 −1.01 aa pass BH only. F42/Y42 misses primary BH; C55 and Y66 are ancestry-sensitive.',
'Historical screening result. The Nov30 stricter follow-up supersedes any claim that G52 is confirmed independently of germline. Do not compare estimates from different samples as if only one method changed.',
['5IVN_A','2P45_B'],[42,52,55,62,66,80],
'Forest plot from batch1 primary_results.csv; a prominent “later assessment: E24” ribbon.',
'Follow G52 with stricter uncertainty and original nucleotide checks; retain D62/R80 as secondary hypotheses.', ['batch','followup'],['zhang2025'])

E('E03','Most fully matched architecture tests could not be estimated','architecture','project','insufficient_support','experimental-coordinate association audit',
'Do those amino-acid states distinguish loop architecture within comparable ancestry?',
'Strong pooled differences can disappear as estimable comparisons once controls are imposed.',
'Experimental structures matched by publication/species/ancestry, with length adjustment; overlap counted before interpreting effects.',
'G52/L52, W52/L52, C55/A55 and R80/S80 had zero strict within-stratum overlap. F42/Y42 had 32 structures in ten groups: contact −3.0 pp [−24.4,+18.3], reach −1.02 Å [−4.39,+2.35].',
'Missing overlap is not a negative biological result. The F42 estimate is imprecise and does not prove absence. This earlier geometry used midpoint/reach, not formal base kink.',
['2P45_B','7ON5_A'],[42,52,55,62,66,80],
'Availability matrix: estimable / insufficient df / no within-group variation, with n in each cell.',
'Seek matched variation rather than extrapolate a more flexible model across empty cells.', ['batch'])

E('E04','Similar CDR3s travel with similar surrounding sequences','sequence','project','supported_observational','fixed-length sequence neighbourhood analysis',
'At the same CDR3 length, what else is similar when loops differ by only one residue?',
'Length must be held fixed before interpreting amino-acid similarity.',
'Catalogue: 38,502,148 verified domains and 13,240,812 distinct CDR3s; inference panel 673,111 domains. Controls differ at ≥5 CDR3 sites but match study/length/species/inferred V/J.',
'One-residue neighbours have +11.0 pp framework, +33.0 pp CDR1 and +37.2 pp CDR2 identity surplus; q=.000392 each. The within-programme pattern survives measured ancestry/tetrad/loop-length restrictions. Across-programme effects are smaller in the primary comparison.',
'Dependent repository observations, not known evolutionary substitutions. Related lineage, selection and engineered-library design remain possible explanations.',
['5IMM_B'],[],
'Three surplus bars with CIs, then a separate cross-programme panel. Show the full-catalogue counts only in a scope chip.',
'Match the amount of framework difference to see how much shared background contributes.', ['neighbours'],model='Highlight CDR3, then CDR1/2 and framework on 5IMM as an anatomy guide. Actual neighbour sequence examples must come from the source report; this single structure is not the tested pair.')

E('E05','Matching framework differences weakens, but does not erase, similarity','sequence','project','supported_observational','matched controls and held-out prediction',
'How much of the CDR3–CDR1/2 association tracks the surrounding framework?',
'Two similar loop sequences may share ancestry and context rather than directly require one another.',
'Same 22,223 one-residue comparisons across 13 sufficiently supported programmes; controls additionally match framework substitution/gap burden.',
'CDR1 surplus 23.38→13.50 pp [3.08,23.93], q=.0232; CDR2 25.42→15.97 pp [7.34,24.59], q=.00664. Held-out linear error falls 19.79→11.88 pp with framework features; extra CDR3 features give 11.97. Nonlinear 10.27→10.31.',
'Matching mismatch burden is not matching every residue identity. The reductions are not causal percentages explained; identical-framework-only inference had only three supported programmes.',
['5IMM_B'],[],
'Paired before/after bars on the SAME rows; adjacent small prediction-error plot, lower better, no causal pie chart.',
'Use exact framework strata and concrete contact hypotheses.', ['drivers'])

E('E06','A fixed CDR3 length does not lock one CDR1/2 amino acid','sequence','project','not_supported','conservation and multiplicity-controlled site tests',
'Are any CDR1/2 positions essentially fixed by exact CDR3 length?',
'A strong overall similarity signal could still come from variable family-specific residues.',
'366 well-supported exact-length × base-position cells; programme-balanced amino-acid frequencies.',
'No cell reaches 95% for one amino acid; maximum ≈89.7% G27 at length23. At length18, modal A38 is only40.5% and S57 38.1%. No individual site-neighbour effect survives the 947-test family after framework matching.',
'This rejects a near-deterministic rule in these supported cells, not all context-specific preferences. Gaps are not amino-acid identities.',
['5IMM_B'],[27,38,57,64],
'Compact length18 sequence-logo bars for selected sites, visibly show all remaining amino acids and gaps separately.',
'Look at geometry and inherited background instead of searching for one universally fixed residue.', ['drivers'])

E('E07','The CDR1–CDR3 stem contact is more conserved than its sidechain','contacts','project','completed_descriptive','experimental structures',
'Can the same contact location tolerate several amino acids?',
'Backbone atoms can create a shared contact despite different sidechains.',
'Historical Nov28 cohort: 563 full-sequence representatives with known publications; ≤4.5 Å heavy-atom distance and sequence separation≥4.',
'Position38 contacts CDR3 in563/563; CDR3 N2 contacts CDR1 in563/563, specifically N2–38 in559/563. At38, nearest atoms are backbone–backbone in1,609/2,870 residue-pair contacts (56.1%).',
'N2 means the second CDR3 residue, not an asparagine. Historical cohort precedes later provenance exclusions. Closest atoms are not hydrogen-bond assignments, and sidechain identity can still affect packing/conformation.',
['5IVN_A','5IMM_B'],[38,106],
'Small contact-frequency bars plus backbone/backbone-sidechain/sidechain counts. Denominator 2,870 contacts differs from563 structures.',
'Test backbone conformation/contact persistence, not only residue replacement.', ['drivers'],model='Zoom to IMGT38 and the second CDR3 residue. Show N–Cα–C–O backbone atoms as one explicit backbone trace, with the R group drawn separately. Compute/display the actual atom pair from supplied contacts; do not invent an H bond.')

E('E08','Unchanged CDR1/2 sequence can hide large structural shifts','contacts','both','completed_descriptive','published structure comparison',
'Does identical loop sequence mean identical loop conformation?',
'Our sequence associations alone cannot reveal changes in backbone placement.',
'4POY-A versus4PPT-A: identical CDR1/2 sequences; length14 CDR3 differs Q↔E at its sixth residue, while ligand/state also changes.',
'Framework Cα RMSD≈0.38 Å, CDR1≈4.69 Å, CDR2≈2.44 Å after framework alignment.',
'Known metal-switch system from literature. The comparison cannot isolate a Q6E causal effect because state/ligand also differs.',
['4POY_A','4PPT_A'],[],
'Three RMSD bars beside the measured overlay. Label state difference prominently.',
'Hold ligand/antigen/metal state constant in mutation experiments.', ['drivers'],['fanning2014'],animation='Cross-fade between two labeled experimental structures; no interpolated trajectory presented as measured motion.')

E('E09','CDR1 and CDR2 lengths do not show a general seesaw rule','sequence','project','not_supported','controlled length analysis',
'Does a longer CDR1 get compensated by a shorter CDR2?',
'The loops are spatially nearby, but spatial proximity does not guarantee length compensation.',
'Same study/species/V/J and exact CDR3 length; one-residue CDR3 neighbours.',
'88.91% both lengths unchanged;9.34% one changes;0.89% opposite;0.86% same direction. Exact nonzero cancellation occurs in0.32% of all pairs. Adjusted slope −0.042 aa/aa [−0.107,+0.023], q=.321.',
'No supported general compensation; rare architecture-specific cases remain possible. Total loop length is not three-dimensional compactness.',
['5IMM_B'],[],
'Stacked count/proportion chart plus a slope-and-CI dot crossing zero. Do not make opposite changes look common by showing only changed pairs.',
'Treat CDR lengths as separate variables and test contact-specific interactions.', ['drivers'])

E('E10','No reproducible CDR3 substitution rule emerged','sequence','project','not_supported','multiple-testing-controlled sequence analysis',
'Which CDR3 positions, charge changes or amino-acid exchanges require CDR1/2 changes?',
'This was the natural mechanistic follow-up to the similarity association.',
'Matched exact-length comparisons: position/end distance, charge, cysteine, proline, glycine, aromatic/hydrophobic and exact exchange terms; framework differences controlled.',
'No primary CDR3 position/chemistry term survives correction. No exact exchange survives190×2 tests; no extra site-level feature survives374 tests. Structural contact propensity adds no supported predictor (minimum q≈.303).',
'Insufficiently replicated conditional/rare effects could exist. Isolated sensitivity hits (e.g. charge) must not be promoted into confirmed rules.',
['5IMM_B'],[],
'A small hypothesis matrix with tested/not-supported and corrected q values. Avoid a ranked “winner” for failed families.',
'Reduce the hypothesis space using real contacts and controlled perturbations.', ['neighbours','drivers'])

E('E11','The identical outside sequence supports many observed CDR3s','sequence','project','completed_descriptive','exhaustive repository grouping',
'How much CDR3 variation appears with precisely the same framework and CDR1/2?',
'Exact measured context is a stronger restriction than a coarse family label.',
'Strict boundaries included. 1,949,019 repeated framework groups;1,249,456 repeated groups identical everywhere outside CDR3.',
'247,097/1,249,456 groups (19.8%) contain multiple CDR3 lengths; among groups with≥100 distinct sequences,80.6% do. Framework+CDR2 groups1,624,529; framework+CDR1 groups1,574,962.',
'Observed repository diversity is not validated folding tolerance. Depth changes the chance of observing diversity. Groups are not germlines or verified clones.',
['5IMM_B','9EZU_B'],[],
'Nested matching requirements plus fraction with multiple lengths by sampling depth. Do not turn these counts into a total-VHH-space coverage estimate.',
'Examine structure/chemistry within matched contexts while retaining ascertainment.', ['identical'],model='Use a schematic fixed outside-CDR3 sequence with CDR3 alternatives from the source catalogue. 5IMM/9EZU may illustrate identical framework only, NOT identical CDR1+CDR2, because CDR2 differs.')

E('E12','An apparent compensation trend was driven by comparison structure','sequence','project','revised_interpretation','exact-context regression and sensitivity',
'Does changing CDR1 or CDR2 systematically change CDR3 chemistry?',
'Deduplication makes an exact outside-CDR3 match necessarily differ in CDR3, unlike nearby outside contexts.',
'8,771,259 singly study-linked domains;14 chemistry/length tests. Detailed framework/species-matched pairs checked after excluding near-CDR3 components.',
'Full-catalogue minimum q=.693. Initial dissimilarity slopes −3.03/−2.91 pp per10pp other-loop difference shrink to−0.53(q=.418)/−0.28(q=.846) after component exclusion. No reliable general compensation.',
'Near-CDR3 components are not known clones, and their exclusion may also remove genuine signal. This revises the naive trend, not proof of biological independence.',
['5IMM_B'],[],
'Before/after slope plot with a highlighted deduplication explanation. Distinguish sensitivity subset from all-domain chemistry tests.',
'Focus on matched molecular perturbations and selected contact networks.', ['identical'])

E('E13','Some matched frameworks preserve loop geometry despite sequence changes','contacts','project','completed_descriptive','experimental pair geometry',
'Can similar contact patterns persist with quite different CDR3 sequences?',
'The observed repertoire does not identify which changes actually preserve shape.',
'28 equal-length exact-framework experimental pairs with known publications across12 frameworks.',
'All28 CDR3 Cα RMSDs<1.39 Å; median contact-fingerprint overlap83.4%. 5IMM/9EZU:18-aa loops,7CDR3 differences, RMSD0.866 Å and contact overlap68.2%.',
'Related/engineered constructs and selection limit independence. 9EZU is engineered and Nb119-related. Its CDR2 has4 positional substitutions but unit-cost optimal edit distance5: specify the metric.',
['5IMM_B','9EZU_B','6DBA_A','6U14_B'],[57,66,110],
'Pair dots: loop RMSD versus contact overlap, with engineered provenance badge; do not claim all experimental VHHs tolerate these changes.',
'Replace multi-change examples with a controlled two-site cycle.', ['identical','followup'])

E('E14','Older predictors looked better on exposed structures','prediction','project','completed_benchmark','prediction benchmark and training-overlap audit',
'Can NBB2/IgFold reliably label our new loops?',
'A benchmark can look excellent if close training relatives are included.',
'157 fixed sequences;43 experimental references and114 unmeasured repertoire sequences;4 native members per predictor. Nine references have no close hit detected in the audited pools.',
'All43 median CDR3 Cα RMSD: NBB2 .57 Å, IgFold2.03. Screened9:5.46 and7.32 Å; each only2/9 within2 Å. No reliable framework-weighted winner. Repertoire midpoint categories agree85/114, but shape-cluster agreement is weak.',
'No-close-hit is not proven unseen. Nine cases span five exact frameworks. Coarse category accuracy7/9 or8/9 compares with a7/9 majority baseline. Contact metrics used common backbone/Cβ because native IgFold lacks full sidechains.',
['7TJC_A_observed_VHH','7TJC_A_IgFold_sequence','7TJC_A_NBB2_sequence'],[],
'Expose the change in cohort before showing error medians; separate all43 and screened9, no universal model ranking.',
'Keep predicted shape buckets exploratory and audit each new model separately.', ['independent'])

E('E15','Supplying the rest of the structure did not solve difficult loops','prediction','project','not_supported','masked-template reconstruction benchmark',
'Can we predict only CDR3 by giving the model the actual surrounding coordinates?',
'The scaffold may supply important constraints without needing a new full-domain solution.',
'43 references,86 own/cross template conditions,4 IgFold members each. All CDR3 atoms removed from templates; loop sequence remains supplied. Primary9 screened cases.',
'Mean Cα error5.92 Å sequence-only→5.75 own→5.98 cross; same2/9 within2 Å. Own framework-weighted paired change−.161 Å [−.750,+.376]. Median outside drift≈.44 Å: templates are soft guidance.',
'Not a dedicated missing-loop neural model and not evidence that surroundings do not matter biologically. Own context is deliberately optimistic. No speed-up was established.',
['7TJC_A_observed_VHH','7TJC_A_IgFold_sequence','7TJC_A_IgFold_own','7TJC_A_IgFold_cross'],[],
'Nine paired error lines, labeled input conditions; show actual supplied/masked segments. Mean and median are different summaries.',
'Try explicitly sampled, complete-scaffold reconstruction only after a stronger benchmark.', ['scaffold'],animation='Hide CDR3 coordinates in the input illustration, then reveal the actual prediction overlay. Never show the native loop influencing selection.')

E('E16','Local physical refinement had many invalid outputs','prediction','project','not_supported','bounded minimization diagnostic',
'Does fixing or locally relaxing the scaffold rescue a grafted predicted loop?',
'Poor geometry can be introduced by grafting even when backbone placement seems plausible.',
'Nine targets;72 canonical-disulfide fixed/local refinements plus16 extra-bond settings; bounded minimization, not exhaustive sampling or molecular dynamics.',
'42/72 canonical runs pass geometry/residual-force screens. Extra-bond comparisons: only2 pairs pass both settings, from one target. No general rescue established.',
'Pass-only medians compare different survivors. Failed runs stay in denominators. A prescribed disulfide is an input assumption, not a predicted discovery.',
['9Y3I_F_observed_VHH','9Y3I_F_IgFold_own'],[55,104,118],
'Attempted→valid→valid-and-accurate funnel by setting, plus explicit failure reasons.',
'Repair missing outside geometry, use true loop sampling and reference-free selection before expanding.', ['scaffold'])

E('E17','A new model needed a new exposure screen','prediction','project','completed_audit','model-specific provenance audit',
'Could the new NbForge comparison reuse the old nine screened targets?',
'Training independence is model/checkpoint-specific.',
'Screen new model pools, dates, exact sequences and CDR3 relatives before selecting cases.',
'Old nine:8 exact sequences and1~95% CDR3 match in the screened pre-weight-commit pool. New five: no≥80% H3 match in screened structural pools.',
'NbForge/Boltz exact training and distillation membership remain incomplete; call these exposure-screened, not leak-free. A different PDB ID is not independence.',
['9VWQ_A_reference'],[],
'Per-case × per-model exposure matrix: exact / close / none detected / unknown; do not collapse unknown into clean.',
'Run the frozen five-case sequence-only benchmark and retain uncertainty.', ['benchmark','methods'])

E('E18','Five-case benchmark: no universal winner, large loop errors remain','prediction','project','completed_benchmark','experimental-reference prediction comparison',
'How well do NbForge, Boltz-2 and Protenix reproduce CDR3?',
'Detailed contacts require more than a plausible whole-domain cartoon.',
'5 new cases,255 predictions:5 NbForge,125 Boltz,125 Protenix. Sequence-only; no native templates, contacts, bond restraints or antigen. Primary: H3 N/CA/C/O RMSD after framework backbone fit.',
'Median RMSD3.64/4.70/2.85 Å;≤2 Å0/5,1/5,2/5; median contact F1 .67/.58/.81 respectively. Protenix lowest median here; 9Y7F top models all~11.10–12.29 Å despite framework errors<1 Å.',
'Only5 targets, not255 independent experiments. New metrics/cohort differ from the NBB2/IgFold panel; no combined league table. Bound experimental state versus monomer input does not prove induced fit.',
['9Y7F_A_reference','9Y7F_A_nbforge','9Y7F_A_boltz','9Y7F_A_protenix'],[],
'Five-case dot plot with per-model symbols; toggle matched overlay, CDR3-only error and contacts. Keep invalid chemistry warnings visible.',
'Expand independent cases and calibrate reference-free ranking before designer scoring.', ['benchmark'])

E('E19','Sampling a good loop is different from selecting it','prediction','project','completed_benchmark','ranking diagnostic',
'Does the model choose the most accurate structure it generates?',
'Best-against-reference accuracy is not available when the true structure is unknown.',
'Boltz-2 ranked ensemble for9VWQ; ranking frozen before reference comparison.',
'Rank1 has5.14 Å H3 backbone RMSD; a sampled rank19 loop has0.77 Å. Oracle-best figures describe potential sampling, not deployable prediction accuracy.',
'Do not substitute the rank19 result for the primary rank1 output. The supplied molecular pack includes top-ranked models; rank19 is a chart-only diagnostic unless its actual coordinates are explicitly imported.',
['9VWQ_A_reference','9VWQ_A_boltz'],[],
'All25 sample errors by native rank, mark rank1 and rank19 from all_sample_metrics.csv.',
'Calibrate a reference-free ranking method on independent cases.', ['benchmark'])

E('E20','Disulfides and valid chemistry need their own scorecard','prediction','project','completed_benchmark','bond/contact/geometry diagnostic',
'Can a model get loop RMSD partly right but miss a bond or distort chemistry?',
'Mechanistic interpretation requires actual partner geometry, not a nice ribbon.',
'Three benchmark targets with an extra disulfide; peptide distances, clashes and coverage assessed on all outputs.',
'NbForge and Protenix recover3/3 extra pairs, Boltz2/3. Boltz9YZ8 C55–C109 SG distance8.35 Å vs2.24 observed. NbForge9VWQ has16 out-of-range peptide C–N distances; Protenix9Y7F has a severe nonlocal clash.',
'Distance alone is not full bond chemistry. Preserve invalid primary outputs with flags; do not silently repair or omit them. Reference bond status and intended restraints are different concepts.',
['9YZ8_B_reference','9YZ8_B_boltz','9YZ8_B_nbforge','9YZ8_B_protenix','9VWQ_A_nbforge'],[55,109],
'S–S distances by case/model with an explicitly defined geometric band; a separate geometry-pass matrix.',
'Require acceptable chemistry before detailed contact-based hypotheses.', ['benchmark'])

E('E21','Flexibility scores describe assumptions, not measured motion','prediction','project','completed_descriptive','ITsFlexible classifier evaluation',
'Could a difficult loop have several plausible conformations?',
'Coordinate error and flexibility are different questions.',
'40 scores:5 cases × experimental/top3 predicted structures ×2 definitions, internal loop and anchors.',
'Scores are available for both definitions and change with the structural input; they are separate classification outputs, not new coordinate ensembles.',
'Single experimental conformers do not validate flexibility. Scores are not calibrated VHH probabilities; model disagreement is not a measured ensemble or population.',
['9Y7F_A_reference','9Y7F_A_protenix'],[],
'Two aligned score plots, loop vs anchors; show model input and label “classifier score”, not percent flexible.',
'Validate against alternate conformers or solution measurements; do not excuse prediction errors as flexibility.', ['benchmark','methods'],['its'])

E('E22','Longer loops contact positions57 and66 more often after controls','contacts','both','supported_observational','experimental-coordinate adjusted association',
'Does the recurring surface still relate to length after ancestry, study and residue identity are considered?',
'Earlier heatmaps could combine inherited preferences, study composition and more contact opportunities in long loops.',
'Nov30:262 informative experimental domains; within-publication adjustment for species, masked V/J ties, mismatch and tested-site amino acid.76/78 active publications for57/66.',
'Per+4 CDR3 residues:57 any-contact +26.57pp [12.71,40.44],66 +20.56pp [6.65,34.47]. Partner counts +.682 and+.715. All6contact endpoints pass BH across13 designated tests;4probability/count endpoints pass BY. Normalized partner fractions narrowly miss BY.',
'Retrospective association, not folding requirement, contact energy or a universal contacts-per-residue law. Only solved/selected structures; no independent replication. Related studies/molecules may remain.',
['5IMM_B','9EZU_B','7ON5_A'],[57,66,110],
'Primary forest plot in percentage points per+4aa; switch to count/fraction with separate units. Show descriptive length bins only as a different view.',
'Use observed atom partners to design the57–110 cycle.', ['followup'],['zhang2025'],animation='Highlight57 and66, then their observed CDR3 partners. Grow chart effects, not the protein loop; do not morph one measured structure into a hypothetical length series.')

E('E23','A base kink is not the same as a folded-back midpoint','architecture','both','completed_descriptive','experimental geometric classification',
'Are two frequently used architecture labels actually equivalent?',
'Conflating them can manufacture stronger sequence rules.',
'516 near-CDR3 representatives with known publication and measurable angles; base geometry separated from central-window framework contact.',
'Kinked base327:208 contacting,37 detached,82 mixed. Extended base127:10 contacting,88 detached,29 mixed. Other62:25/14/23. Exceptions are retained.',
'Base alpha/tau windows and midpoint±2 window answer different questions. Midpoint is5residues for odd lengths,4for even. Neither measures solution flexibility or folding independence.',
['7ON5_A','5IVN_A'],[104,115,116,117,118],
'3×3 count matrix or linked alluvial with real counts; use selected cases from experimental_geometry.csv for exceptions, not assumed exemplars.',
'Analyze topology/shape separately; strict matched topology tests remain insufficient.', ['followup'],['dizicheh2023'],model='Show one close-up of IMGT115–118 base geometry and a separate central-loop spotlight. Select geometry labels from the supplied measurements; do not assign categories by eye.')

E('E24','G52 remains a conditional lead, not a confirmed independent rule','ancestry','both','insufficient_support','stricter controlled follow-up',
'Does G52 predict longer CDR3 after ancestry and study effects are handled conservatively?',
'The initial strong screen needed reassessment under better ancestry and clustered uncertainty.',
'47,611 informative rows,7programmes; primary provider V/J study/species strata, near-CDR3 redundancy control; CR1, full jackknife and sign-flip conservative inference.',
'G52−L52 +1.743aa [−.134,+3.621], un-gated p=.0635. Effective programme support3.53 fails planned≥4 gate. Exact otherwise-identical framework variation only4 sequences; also fixing CDR1/2 leaves0 in this sample.',
'Not a confirmed causal or ancestry-independent length rule. Missing exact-context overlap is a sample limitation. A residue swap cannot change an encoded CDR3 length.',
['2P45_B','7ON5_A','7NP9_C','7UTG_A'],[52],
'Current forest plot with shaded zero; separate historical and same-row control panels. Show7actual vs3.53effective information support without calling3.53 donors.',
'Improve donor ancestry and test G/L compatibility across controlled loop backgrounds.', ['followup'],['zhang2025'])

E('E25','Original DNA helps audit ancestry but does not settle G52','ancestry','project','insufficient_support','target-masked nucleotide reassignment',
'Would ancestry inferred without the entire target codon change the conclusion?',
'Protein-level ancestry can hide synonymous evidence and depend on the tested amino acid.',
'65,480 original observations;65,464 translate exactly;65,365 pass paired coverage filters.73pinned functional alpaca V alleles; whole target codon masked; provider J retained; repeated observations not independent.',
'On the SAME44,400 overlap rows: masked-nucleotide G52 effect+2.303aa [−.055,+4.662] vs provider+1.531 [−.122,+3.185]. Both intervals include zero; effective support still inadequate.',
'Reference-distance reassignment, not donor genotyping, IgBLAST, IgDiscover or novel-allele inference. Not all species have equally complete references.',
['2P45_B'],[52,55],
'Two estimates on identical rows, then originalDNA→translation→masked-reference schematic. Keep observations/proteins distinct.',
'Use suitable donor-labelled repertoires and independent germline validation.', ['followup'],['igdiscover','partis'])

E('E26','The dramatic pooled cysteine switch was substantially confounded','cysteines','project','revised_interpretation','species/selection audit and conditional tests',
'Does a CDR1 cysteine replace C55 as the alternative anchor?',
'A striking pooled percentage can combine species differences and selected amino-acid states.',
'FERG with CDR3 cysteine; compare noCDR1C vsCDR1C, first pooled then species-matching alpaca, then A/C-only selection.',
'Pooled C55:90.6% vs3.9%. Strict alpaca:95.0% vs78.8%. Strict alpaca A/C-only:99.8% vs99.6%. No adjusted designated cysteine test passes the independent-support/inference requirements.',
'These frequencies condition on CDR3 cysteine; do not reverse them into P(CDR3C|C55). A/C selection changes the denominator. No confirmed universal anchor switch; no proof that extra bonds are irrelevant.',
['5IVN_A'],[38,55,110],
'Three clearly labeled paired-bar panels with counts: pooled, alpaca allstates, alpaca A/Conly. Animate composition/filter changes without reusing a denominator.',
'Separate species, exact cysteine position and observed bond topology.', ['followup'])

E('E27','“A cysteine in CDR1” hides different positions','cysteines','project','completed_descriptive','position-specific species audit',
'Is every extra CDR1 cysteine a plausible equivalent anchor?',
'Position38 and a cysteine elsewhere in CDR1 occupy different geometries.',
'Broad FERG/CDR3C subgroup; locate CDR1 cysteine rather than merely count it.',
'Bactrian CDR1C sequences:9,928/9,977 includeC38; alpaca72/298. Alpaca C55 prevalence54.2% withC38 vs86.7% with otherCDR1C. Some groups have odd total cysteine counts.',
'Small selected subgroups and possible unpaired cysteines. Sequence presence and a predicted line do not establish a disulfide partner. Broad and strict alpaca denominators differ.',
['5IVN_A'],[28,36,37,38,55,110],
'Position lollipop track on CDR1 plus species-wise counts, not one “CDR1C” checkbox.',
'Verify actual S–S connectivity in selected perturbations.', ['followup'])

E('E28','Engineering provenance changes what the structure pair proves','contacts','project','revised_interpretation','provenance and exclusion sensitivity',
'Are5IMM and9EZU independent natural solutions?',
'A compelling overlay can misleadingly look like evolutionary convergence.',
'Publication/deposit audit; exclude all EvolveX publication structures, in addition to previously excluded9G13.',
'9EZU is engineered and related to Nb119. Removing the publication leaves the six length/contact slopes unchanged because these structures had no within-publication length contrast.',
'Unchanged slopes do not certify every remaining construct natural or remove all engineering selection. Keep the pair as an engineering illustration.',
['5IMM_B','9EZU_B'],[57,110],
'One explicit lineage/provenance arrow, plus before/after contact estimates. No two-independent-study badge.',
'Use one fixed parent for the new cycle and independent backgrounds later.', ['followup','independent'],['evolvex','nb119'])

E('E29','The57–110 network also touches antigen','contacts','project','completed_descriptive','new original-coordinate audit',
'Would a binding change isolate an internal folding interaction?',
'The same residues may contact both the protein and its target.',
'Archived5IMK/L/M/O: identical Nb119 sequence, human or mouse antigen complexes; actual atom contacts checked.',
'R57–D110 distances2.641,2.947,2.810,2.771 Å. W58–D1102.88–2.93 Å. Both R57 andD110 also contact antigen in all four structures; human and mouse partners differ.',
'Four crystal forms, one parent and one publication, not four biological replications. Bound structure does not prove an apo salt bridge. Distance is not energy; R→G changes flexibility as well as charge.',
['5IMK_B','5IML_B','5IMM_B','5IMO_B'],[57,58,66,110],
'Internal contact distance across four forms, then toggle antigen contacts. Show antigen author numbering separately from VHH IMGT.',
'Primary proposed pilot should be antigen-free thermal behavior; binding later cannot alone validate folding.', ['pilot'],['nb119'],model='Start on5IMM R57 NE–D110 OD1 at2.810 Å. Add W58 NE1–D110 OD1. Toggle actual antigen chainA (mouse for5IMM/5IMO, human for5IMK/5IML), keeping it pale; display nearest actual atom pairs from antigen_contact_audit.csv.')

E('E30','Numbering and predictor definitions needed correction','ancestry','project','completed_audit','literature/artifact interpretation audit',
'Are published residue numbers and prediction claims describing the same variables?',
'A hidden-CDR3 predictor must not accidentally contain a CDR3 residue under another numbering scheme.',
'Independent AntPack Kabat/IMGT mapping on12examples; reviewed literature artifact and NbFrame inputs.',
'Kabat94 maps toIMGT106 in all checked examples; AHo107 maps toIMGT105 in the NbFrame audit. Both are inside our CDR3. “Germline is the best predictor” was not established by the artifact ranking.',
'Example-set crosswalk, not a universal mapping of every insertion. Removing classifier features requires retraining, not zeroing at inference. Prior length baselines are historical context, not a new run.',
['5IMM_B'],[42,49,50,52,55,80,105,106],
'Three aligned numbering tracks with inside-CDR3 boundary highlighted; small known/untested method list.',
'Keep full-sequence architecture prediction separate from hidden-loop length prediction.', ['artifact','review'])

E('E31','Method review separated prediction, reconstruction and flexibility','prediction','project','completed_review','tool and literature review, not all methods run',
'Which tool actually answers which question?',
'H3-OPT,ITsFlexible,NbForge and template models do different jobs.',
'Reviewed primary papers/official implementations for NbForge,Boltz,Protenix,ITsFlexible,H3-OPT,GenKIC,Ibex,AlphaFlow,DiffAb,BioEmu2 and ABlooper.',
'NbForge/Boltz/Protenix proceeded to the five-case sequence benchmark; ITsFlexible supplied scores. H3-OPT/GenKIC/Ibex/AlphaFlow/DiffAb/BioEmu2/NbFold were not new project benchmark runs.',
'Capability review is not an accuracy ranking. H3-OPT has proprietary dependencies and pass-through/template branches; GenKIC is a future fixed-loop sampling option, not what our bounded minimizer did.',
['9VWQ_A_reference'],[],
'Task × model matrix with “reviewed”, “run”, “not yet tested”, and input requirements. Keep NbFold, NbFrame and NbForge distinct.',
'Evaluate future methods only on a defined audited task and panel.', ['methods','review','benchmark'],['h3opt','its','ali2026','boltz','protenix'])

E('P01','Prepared: four variants to test57–110 thermal interaction','next','project','planned_not_run','proposed wet-lab pilot; no assay results',
'Do two position changes interact in antigen-free thermal behavior?',
'A fixed parent removes the many linked differences in the engineered structure pair.',
'Nb119 parent R57/D110; R57G;D110N;double.125aa,CDR3 length18,canonical cysteines unchanged. Request3independent expression/purification blocks×4variants,2technical scans/preparation.',
'Preparation and sequence/coordinate checks complete. No quote requested, lab disclosure, order or measurements. All Tm fields are missing. Latest stored account snapshot reports wetLabAccess=false.',
'Three blocks are a feasibility/variance pilot, not powered confirmation. Tm interaction=T(G,N)−T(G,D)−T(R,N)+T(R,D), not foldingΔG or isolated salt-bridge energy. Technical scans do not increase independent n.',
['5IMM_B'],[57,110],
'Four-state square with actual supplied sequences; empty result slots labelled “not measured”, never zero-height bars. Future block-wise interaction plot only after data import.',
'If useful thermal interaction: confirm and measure reversible unfolding/structure. If binding-only: investigate antigen contacts. If wide interval: improve precision. If QC failure: retain as outcome.', ['pilot'],['cycle'],model='Show mutant positions on the measured parent with a permanent “parent coordinates; mutant structures unknown” label. Do not fabricate G/N sidechain coordinates or a mutant ribbon.')

E('P02','Prepared candidates: remove the observedC55–C110 bond','next','both','planned_not_run','proposed wet-lab perturbation',
'How much does a real extra disulfide contribute in one fixed background?',
'Sequence-based anchor rules remained confounded; an observed bond is a concrete starting point.',
'5IVN parent, C55A,C110A,double; observed parent SG separation2.054 Å.',
'Exact candidate sequences prepared. No mutant structures, expression, topology mapping or assays generated.',
'Singles deliberately leave one extra cysteine unpaired: mechanistic controls, not recommended designs. Shape, monomer recovery, refolding and stability must be measured separately.',
['5IVN_A'],[55,110],
'Four-state bond-removal diagram with parent-measured vs mutant-unknown badges. No inferred rescue bars.',
'Verify pairing by nonreducing peptide mapping; measure stability/refolding/aggregation and selected structures.', ['followup'],['mendoza2020'])

E('P03','Prepared candidates: testG52/L52 compatibility across backgrounds','next','both','planned_not_run','proposed context-dependent intervention',
'Does residue52 change compatibility with different loops?',
'The observational length association lacks exact-background overlap.',
'Parents2P45-B(G52,14aa),7ON5-A(G52,20aa),7NP9-C(L52,14aa),7UTG-A(L52,11aa),each with reciprocal52swap; a future factorial loop series is still needed.',
'Eight parent/variant candidate entries prepared; none experimentally tested here.',
'Different parents confound sequence with length. Swapping52 does not lengthen the encoded CDR3. A true length-dependence experiment must cross controlled loop variants with residue states.',
['2P45_B','7ON5_A','7NP9_C','7UTG_A'],[52],
'Background ×52state matrix; length tags, unknown outcome cells. Separate planned factorial experiment from the currently supplied single swaps.',
'Improve ancestry evidence and choose controlled short/long loop variants before a causal length claim.', ['followup'],['zhang2025'])

E('P04','Next: resolve donor ancestry and missing contrasts','next','project','planned_not_run','proposed annotation/validation study',
'Can independent donor-specific evidence resolve inherited states?',
'Millions of sequences cannot replace within-background variation and independently supported ancestry.',
'Suitable donor-labelled low-mutation repertoires; individualized inference with independent validation; retain ties and exact overlap checks.',
'Not performed. Original target-masked DNA audit is complete, but is not this donor-genotype study.',
'Do not relabel provider calls or reference-distance assignments as verified genotypes or known clones.',
[],[],
'Decision gate: suitable donor metadata? independent allele evidence? within-stratum state overlap? If no, retain uncertainty.',
'Only then retest conditional length/architecture and held-out donor/study transfer.', ['followup'],['igdiscover','partis'])

E('P05','Next: architecture-specific prediction with honest holdouts','next','project','planned_not_run','proposed predictive validation',
'Can architecture/topology organization improve prediction beyond a direct model?',
'Simple global residue rules have not explained exact length or reliable loop geometry.',
'Keep outside-CDR3-only length prediction separate from full-sequence geometry. Architecture gates for hidden-length prediction must be trained out-of-fold using only permitted inputs.',
'Not executed. No new calibrated folding probability or designer score has been added.',
'A gate derived from the same inputs adds no information in principle; benefit must be demonstrated on held-out programmes. True test geometry or full-CDR3 predictions would leak the answer.',
[],[],
'Two model paths with identical allowed inputs → held-out MAE/calibration comparison; empty result panel until run.',
'Use a stronger independent structure panel, valid chemistry and prospective measurements before rules affect design.', ['review','benchmark'])

# A directed evidence graph, drawn as a decision tree with cross-links. All nodes open a full card.
edge_list=[
('L01','E30','defines inputs'),('E30','E01','requires assignment audit'),('E01','E02','motivates controlled screen'),('E02','E03','tests architecture'),('E02','E24','stricter follow-up'),('E24','E25','tests ancestry sensitivity'),('E25','P04','requires better ancestry'),('E24','P03','motivates compatibility test'),
('L01','E04','motivates sequence matching'),('E04','E05','tests shared background'),('E05','E06','tests fixed sites'),('E05','E10','tests substitution drivers'),('E04','E09','tests length compensation'),('E05','E11','tightens framework matching'),('E11','E12','audits apparent trend'),('E11','E13','checks measured geometry'),
('L03','E07','motivates contact anatomy'),('E07','E08','shows sequence/shape distinction'),('E07','E22','focuses contact hypotheses'),('L01','E22','literature context'),('E13','E28','requires provenance correction'),('E28','E22','sensitivity check'),('E22','E29','selects actual partners'),('E29','P01','motivates antigen-free pilot'),('E08','P01','requires state control'),
('L03','E23','tests separate geometry definitions'),('E03','E23','measures explicit geometry'),('E23','P05','motivates architecture strata'),
('L02','E26','tests universal anchor-switch idea'),('E26','E27','separates cysteine locations'),('E27','P02','requires observed topology'),('L02','P02','motivates bond perturbation'),
('E11','E14','needs structural labels'),('E14','E15','tests supplied context'),('E15','E16','tests physical refinement'),('E16','E31','motivates method review'),('E31','E17','requires model-specific audit'),('E17','E18','selects five-case benchmark'),('E18','E19','tests ranking'),('E18','E20','tests chemistry'),('E18','E21','separates flexibility'),('E19','P05','requires calibrated selection'),('E20','P05','requires valid geometry'),('E21','P05','requires motion validation'),('P04','P03','would improve background selection')]

graph={'schema_version':'1.0','title':'Why we ran each experiment — and what to do next','default_selected':'E22',
'view':'Top-to-bottom decision tree with expandable branches and explicit cross-links; edges mean reasoning/evidence, not molecular causation.',
'branches':[{'id':'ancestry','label':'Inherited background & residue52'},{'id':'sequence','label':'Similar loops & shared context'},{'id':'contacts','label':'Recurring contact surfaces'},{'id':'cysteines','label':'Cysteine anchors'},{'id':'architecture','label':'Which kind of loop shape?'},{'id':'prediction','label':'Can we trust predicted structures?'},{'id':'next','label':'Next experiments — not yet run'}],
'palette':{'literature':'#2359B8','project':'#7C3DA8','both':'#00796B','negative_or_revised':'#C65102','insufficient':'#64748B','planned':'#334155'},
'encoding':'Origin controls the left stripe/icon and written badge. Negative/revised results use orange border/status chip while retaining the origin stripe. Insufficient support is grey, planned is dashed/hollow, historical is muted with supersession link. Colors never encode molecular region.',
'nodes':[dict(id=e['id'],experiment_id=e['id'],title=e['title'],branch=e['branch'],origin=e['origin'],status=e['status'],node_type='planned_experiment' if e['status']=='planned_not_run' else 'literature' if e['origin']=='literature' else 'finding')for e in experiments],
'edges':[dict(id=f'edge{i+1}',source=a,target=b,label=label,kind='proposed_dependency' if a.startswith('P') or b.startswith('P') else 'reasoning',executed=not(a.startswith('P') or b.startswith('P')))for i,(a,b,label)in enumerate(edge_list)],
'conditional_decisions':[{'experiment_id':'P01','pending':True,'branches':[{'if':'Reproducible thermal interaction and acceptable QC','then':'Confirm with more independent preparations, reversible unfolding and structural checks.'},{'if':'Binding changes without a thermal effect','then':'Investigate direct antigen contacts; do not call this improved folding.'},{'if':'Small effect but wide interval','then':'Improve precision; do not conclude dispensability.'},{'if':'Expression, aggregation or transition failure','then':'Retain as outcome; equilibrium energy interpretation may be unavailable.'}]}, {'experiment_id':'P05','pending':True,'branches':[{'if':'Architecture-gated model improves held-out calibrated prediction','then':'Validate in independent cohorts and prospective measurements.'},{'if':'No reliable gain over same-input direct model','then':'Retain simpler predictor and preserve descriptive architecture findings.'}]}],
'supersessions':[{'old':'E02','new':'E24','reason':'Stricter support/uncertainty and ancestry audit; G52 is conditional, not confirmed.'},{'old':'E13','new':'E28','reason':'Correct engineered 9EZU provenance; retain measured geometric comparison.'},{'old':'E14','new':'E17','reason':'Independence label does not transfer from older predictors to NbForge.'}],
'novelty_notice':'Data-led means discovered/reanalysed in this project, not proven absent from literature. Both means the broad phenomenon has literature support; the exact conditional estimate remains a project result.'}

# Analysis

Derives the statistical patterns that guide design, from the ~12M-sequence
camelid repertoire set.

| File | Purpose |
|---|---|
| `unified_analyzer.py` | Main analysis pipeline — hallmark family enumeration, vernier preference extraction, per-position statistics |
| `compensation_rules.py` | Conditional / compensation rule extraction: which framework positions must co-vary |
| `annotate_shards.py` | IMGT annotation of repertoire shards |
| `analysis_rules_v7.json` | Derived conditional rule base, consumed via the designer's `--rules` flag |
| `analysis_vernier_archetypes_v7.json` | Family-specific vernier patterns (`--archetypes`); also the consensus source for patch-repair tracks |
| `analysis_summary_v7.json` | Summary statistics for the above |

The two rule/archetype JSON files are inputs to every designer run:

```bash
python run_designer_heimdall_esmfold.py \
    --rules analysis/analysis_rules_v7.json \
    --archetypes analysis/analysis_vernier_archetypes_v7.json \
    ...
```

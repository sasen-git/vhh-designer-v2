"""Remove only reproducible comparison scratch after all results and QA pass."""
import json,shutil,time
from build import OUT

def main():
    assert (OUT/'COMPLETE.json').exists(), 'Analysis must finish before cleanup'
    checks=json.loads((OUT/'checks.json').read_text())
    assert checks['full_framework_aggregation']=='passed' and checks['final_visual_qa']=='passed'
    assert json.loads((OUT/'artifact_checks.json').read_text())['passed']>50
    before=shutil.disk_usage(OUT).free
    paths=list((OUT/'shared_linclust_pref').glob('pref*'))
    for label in ['09','095','0975']:
        paths.extend(OUT/('clusters_'+label)/name for name in ['shared-workflow','hierarchical-workflow','tmp'])
    removed=[]
    for path in paths:
        if not path.exists() and not path.is_symlink():continue
        # These are task-created cache prefixes, never raw data or result tables.
        if path.is_dir() and not path.is_symlink():shutil.rmtree(path)
        else:path.unlink()
        removed.append(str(path.relative_to(OUT)))
    result={'removed_comparison_cache_paths':removed,'free_bytes_before':before,
      'free_bytes_after':shutil.disk_usage(OUT).free,
      'preserved':'All raw downloads, normalized sequences, provenance, assays, framework memberships, cluster exports, methods and audit records.',
      'completed_at':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())}
    (OUT/'cache_cleanup.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))

if __name__=='__main__':main()

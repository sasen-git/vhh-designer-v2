import json,sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).parent))
from query_library import active_delta_paths,curated_paths

def log(root,n,actions):
    p=root/'_delta_log';p.mkdir(exist_ok=True)
    (p/f'{n:020d}.json').write_text('\n'.join(json.dumps(a)for a in actions))

def test_removed_files_do_not_reappear(tmp_path):
    log(tmp_path,0,[{'add':{'path':'old.parquet'}},{'add':{'path':'keep.parquet'}}])
    log(tmp_path,1,[{'remove':{'path':'old.parquet'}},{'add':{'path':'new.parquet'}}])
    active,v=active_delta_paths(tmp_path)
    assert set(active)=={'keep.parquet','new.parquet'} and v==1

def test_missing_history_is_not_treated_as_complete(tmp_path):
    log(tmp_path,1,[{'add':{'path':'new.parquet'}}])
    with pytest.raises(ValueError,match='Complete transaction history'):active_delta_paths(tmp_path)

def test_deletion_vectors_and_traversal_fail_closed(tmp_path):
    log(tmp_path,0,[{'add':{'path':'x.parquet','deletionVector':{'pathOrInlineDv':'x'}}}])
    with pytest.raises(ValueError,match='deletion vector'):active_delta_paths(tmp_path)
    log(tmp_path,0,[{'add':{'path':'%2E%2E/outside.parquet'}}])
    with pytest.raises(ValueError,match='Unsafe'):active_delta_paths(tmp_path)

def test_curated_snapshot_excludes_backup_copies(tmp_path):
    (tmp_path/'catalog').mkdir();(tmp_path/'derived').mkdir()
    (tmp_path/'derived/a.parquet').touch();(tmp_path/'derived/a 2.parquet').touch()
    manifest=tmp_path/'catalog/curated_index.json'
    manifest.write_text(json.dumps({'tables':{'a':{'path':'derived/a.parquet'}}}))
    assert curated_paths(tmp_path)==[('a',tmp_path/'derived/a.parquet')]
    (tmp_path/'derived/a.parquet').unlink()
    with pytest.raises(ValueError,match='Missing declared'):curated_paths(tmp_path)

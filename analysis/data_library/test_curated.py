import io,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from index_curated import csv_records,numeric,full_sequence

def test_native_missingness_and_censoring_are_not_zero():
    _,line,row=next(csv_records(io.StringIO('name,value,missing\nx,>80,NA\n')))
    assert row['missing']=='NA' and numeric(row['missing']) is None
    assert numeric(row['value']) is None and line==2
    assert numeric('0')==0 and numeric('63.5')==63.5

def test_short_fragments_are_not_assumed_full_sequences():
    assert full_sequence({'Sequence':'EVQLV'})is None
    assert full_sequence({'Sequence':'A'*110})=='A'*110

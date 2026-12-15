"""Independent numerical and data-integrity checks for the scientific follow-up."""
import json,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from stats import _fit,fit,codes,adjust_p
ROOT=Path(__file__).resolve().parents[2];H=Path(__file__).resolve().parent;R=H/'results';D=ROOT/'data_library/derived/compatibility-followup-20261130';checks=[]
def check(name,ok,detail=None):
    assert bool(ok),name
    checks.append(dict(check=name,passed=True,detail=detail))
def dummy_check(x,y,s,g,z,label):
    f=_fit(x,y,s,g,z);assert f is not None
    X=np.column_stack([f['x'],f['z'],pd.get_dummies(f['s'],dtype=float).to_numpy()]);model=sm.OLS(f['y'],X).fit()
    check(label+' explicit-dummy coefficient',abs(model.params[0]-f['beta'])<1e-8)
    # statsmodels counts all clusters, while the study gate counts residual-exposure clusters.
    rawcov=sm.stats.sandwich_covariance.cov_cluster(model,f['g'],use_correction=False)[0,0]
    G=int(f['active'].sum());expected=np.sqrt(rawcov*G/(G-1)*(f['n']-1)/f['residual_df'])
    check(label+' independent clustered covariance',abs(expected-f['se'])<1e-8)
    bs=[]
    for group in f['names'][f['active']]:
        k=f['g']!=group;ff=_fit(f['x'][k],f['y'][k],f['s'][k],f['g'][k],f['z'][k])
        if ff:
            xx=np.column_stack([ff['x'],ff['z'],pd.get_dummies(ff['s'],dtype=float).to_numpy()]);bs.append(sm.OLS(ff['y'],xx).fit().params[0])
    res=fit(x,y,s,g,z)
    if len(bs)==G:check(label+' delete-cluster jackknife',abs(res['se_jackknife']-np.sqrt((G-1)/G*sum((np.array(bs)-np.mean(bs))**2)))<1e-8)
def main():
    expected=(R/'protocol.sha256').read_text().split()[0];check('Frozen protocol unchanged',hashlib.sha256((H/'PROTOCOL.md').read_bytes()).hexdigest()==expected)
    rng=np.random.default_rng(8103);g=np.repeat(np.arange(12),30);s=np.repeat(np.arange(36),10);x=rng.integers(0,2,len(g)).astype(float);z=rng.normal(size=(len(g),2));y=2*x+z@np.array([.3,-.5])+rng.normal(size=len(g))+rng.normal(size=36)[s]
    dummy_check(x,y,s,g,z,'Simulated binary exposure');dummy_check(rng.normal(size=len(g)),y,s,g,z,'Simulated continuous exposure')
    check('Perfect confounding explicitly unavailable',not fit((s%2).astype(float),y,s,g,z)['estimable'])
    check('Single cluster fails inference',not fit(x,y,s,np.zeros(len(g)),z)['inferential'])
    d=pd.read_parquet(D/'structures.parquet');check('9G13 excluded',not d.pdb.str.lower().str.contains('9g13').any());check('Primary publications known',d.loc[d.near_clean,'known_publication'].all());check('Primary near-components unique',not d.loc[d.near_clean,'clean_component'].duplicated().any())
    obs=pd.read_parquet(D/'contact_observations.parquet');q=obs[(obs.site==57)&obs.cutoff.eq(4.5)&obs.near_clean]
    z=np.column_stack([q[['mismatch_surface','J_mismatches']].to_numpy(),pd.get_dummies(q[['species','V_surface','J_surface','aa']],dtype=float).to_numpy()]);dummy_check(q.length4,q.any_contact,codes(q,['citation']),q.citation,z,'Real IMGT57 fit')
    check('Contact fraction denominator',np.allclose(obs.partner_fraction,100*obs.partner_count/obs.cdr3_length))
    check('Three contact zones conserve counts',np.array_equal(obs.partner_count,obs.N_count+obs.C_count+obs.interior_count))
    check('Distance cutoff monotonicity',obs.pivot(index=['instance','site'],columns='cutoff',values='partner_count').diff(axis=1).iloc[:,1:].ge(0).all().all())
    pairs=pd.read_csv(R/'experimental_matched_pairs.csv');check('Matched pair length agreement',all(d.set_index('instance').loc[r.a,'cdr3_length']==d.set_index('instance').loc[r.b,'cdr3_length']for r in pairs.itertuples()))
    primary=pd.read_csv(R/'primary_results.csv');check('13 designated tests retained',len(primary)==13);check('BH recomputation',np.allclose(primary.q_joint13,adjust_p(primary.p)));check('BY recomputation',np.allclose(primary.q_BY13,adjust_p(primary.p,True)))
    seq=pd.read_parquet(D/'sequences.parquet');valid=seq.framework_without52.notna();check('Framework mask reconstructs full framework',all(k.replace('*',a).replace('|','')==fw for k,a,fw in zip(seq.loc[valid,'framework_without52'],seq.loc[valid,'aa52'],seq.loc[valid,'framework_aa'])))
    import antpack
    ann=antpack.SingleChainAnnotator(chains=['H'],scheme='imgt');fresh=seq[valid].sample(300,random_state=20261130)
    for r in fresh.itertuples():
        aa,labels,_,_=ann.trim_alignment(r.sequence_aa,ann.analyze_seq(r.sequence_aa));lookup=dict(zip(labels,aa));assert lookup['52']==r.aa52 and lookup['55']==r.aa55
        numbered=''.join(a for p,a in zip(labels,aa) if 105<=int(''.join(filter(str.isdigit,p)))<=117);assert numbered==r.cdr3
    check('300 fresh numbering/codon-position checks',True)
    if (R/'nucleotide_audit.json').exists():
        nt=json.load(open(R/'nucleotide_audit.json'));check('Nucleotide target-mask perturbation check',nt['target_masking_invariance_passed'])
        nn=pd.read_parquet(D/'nucleotide_numbered_observations.parquet');from Bio.Seq import Seq
        canon=seq.set_index('id').sequence_aa.to_dict()
        for r in nn[nn.translation_verified].sample(min(300,int(nn.translation_verified.sum())),random_state=17).itertuples():assert str(Seq(r.domain_nt).translate())==canon[r.id]
        check('Independent DNA translation spot check',True)
    output=dict(passed=True,n_checks=len(checks),checks=checks,scope='Numerical/data checks. No new experiment, no browser-rendering verification, no proof of causal identification.');(R/'verification.json').write_text(json.dumps(output,indent=2));print(json.dumps(output,indent=2))
if __name__=='__main__':main()

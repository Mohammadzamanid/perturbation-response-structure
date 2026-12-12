print('=== Stage 1/7 ===',flush=True)
from pathlib import Path
import sys, os, subprocess, hashlib, json, zipfile, shutil, platform
INPUT=Path(os.environ['ICLAC_INPUT'])
WORK=Path('/content/iclac_work')
WORK.mkdir(parents=True,exist_ok=True)
ARCHIVE_NAME='Perturbation_Response_Structure_Repository_v0_8(1).zip'


print('=== Stage 2/7 ===',flush=True)
# Frozen input fingerprints and exclusion lock. Never edit exclusion list after viewing results.
ARCHIVE_SHA = '7beda1ce13fff416276b6780d302fae50d235245e9263730acf3888a22365026'
MODEL_SHA = 'b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa'
AUDIT_SHA = 'de70d5cf6e2239815c29bd69bf3f289f4cf8083bf6d5c6c6086fda806c4588ef'
# Obtain exact private audit via a rights-compliant access arrangement; it is not bundled.
import csv
_audit = INPUT / 'Cell_Line_ICLAC_v14_Private_Audit.tsv'
assert hashlib.sha256(_audit.read_bytes()).hexdigest() == AUDIT_SHA, 'Wrong ICLAC audit file'
with _audit.open(newline='') as _f:
    FLAGGED = sorted(_row['ModelID'] for _row in csv.DictReader(_f, delimiter='\t') if _row['register_status'] in ('Table 1', 'Table 2'))
assert len(FLAGGED) == 21 and len(set(FLAGGED)) == 21
EXPECTED = {'drive': (319,310,23), 'achilles':(401,389,17),'gdsc2':(286,278,12)}

print('=== Stage 3/7 ===',flush=True)
import numpy as np, pandas as pd, requests, importlib.util, itertools
from scipy.stats import pearsonr
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits

def digest(p,method='sha256'):
    h=hashlib.new(method)
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    return h.hexdigest()

# Exact historical locations verified by listing the user's private Google Drive.
HIST=Path('/content/drive/MyDrive/DRIVE_FROZEN_V18')
HISTORICAL={
    'CRISPRGeneEffect.csv': HIST/'data/CRISPRGeneEffect.csv',
    'D2_Achilles_gene_dep_scores.csv': HIST/'achilles_v27_external_validation/data/D2_Achilles_gene_dep_scores.csv',
    'GDSC2_fitted_dose_response_27Oct23.xlsx': HIST/'gdsc_v30_feasibility/data/GDSC2_fitted_dose_response_27Oct23.xlsx',
    '01_corrected_logFCs.tsv': HIST/'sanger_v29_source_replacement/data/EssentialityMatrices/01_corrected_logFCs.tsv',
    'essentiality_matrices.zip': HIST/'sanger_v29_source_replacement/data/essentiality_matrices.zip',
}

def input_candidates(name, alternate=()):
    seen=set()
    for n in (name,*alternate):
        paths=[INPUT/n,INPUT/'provider_cache'/n,HISTORICAL.get(n),Path('/content')/n,Path('/content/drive/MyDrive')/n,Path.cwd()/n]
        for p in paths:
            if p is not None and p.is_file() and p not in seen:
                seen.add(p); yield p

def find_input(name, alternate=(), method=None, want=None):
    for p in input_candidates(name,alternate):
        if want is None or digest(p,method)==want:
            return p
        print('Ignoring mismatched candidate:',p,flush=True)
    return None

print('Checking staged local inputs',flush=True)
for local_name,want in [(ARCHIVE_NAME,ARCHIVE_SHA),('Model.csv',MODEL_SHA),('DRIVE_ATARiS_data.rds','e4aa7dd7c54e8e7e6d032a96983915929c27d377ace4c3ce1da745e7d2f27184')]:
    local=INPUT/local_name
    if not local.is_file(): raise FileNotFoundError(local)
    assert digest(local)==want, f'Input hash mismatch: {local_name}'
    print('Verified:',local_name,flush=True)
src=find_input(ARCHIVE_NAME,('Perturbation_Response_Structure_Repository_v0_8.zip',))
if src is None: raise FileNotFoundError('Place the original v0.8 archive in INPUT or /content.')
assert digest(src)==ARCHIVE_SHA, 'Archive checksum mismatch'
EXTRACT=WORK/'archive'
with zipfile.ZipFile(src) as z:
    assert z.testzip() is None
    for n in z.namelist():
        assert (EXTRACT/n).resolve().is_relative_to(EXTRACT.resolve()), n
    z.extractall(EXTRACT)
R=EXTRACT/'perturbation-response-structure'
manifest=json.loads((R/'SHA256SUMS_STAGED.json').read_text())
assert len(manifest)==170
for p,h in manifest.items(): assert digest(R/p)==h,p
print('Archive: 170/170 checksums verified')
DATA=INPUT/'provider_cache'; DATA.mkdir(exist_ok=True)
from datetime import datetime, timezone
OUT=WORK/('private_results_'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')); OUT.mkdir(exist_ok=False)
# Original archive remains unchanged. Copies for raw reconstruction and analysis are isolated.
C=WORK/'reconstruction'; C.mkdir(exist_ok=True)
for d in ['locks','original_results']:
    shutil.copytree(R/'cca'/d,C/d,dirs_exist_ok=True)
(C/'results').mkdir(exist_ok=True)
(C/'data').mkdir(exist_ok=True)
for n in ['prepare_data.py','run_cca.py','analysis_plan.md']:
    shutil.copy2(R/'cca'/n,C/n)

def obtain(name,method,want,url=None,alternates=()):
    # Local-only for this run: do not retry an already blocked provider endpoint.
    local=find_input(name,alternates,method,want)
    if local is None:
        raise RuntimeError(f'No checksum-valid local copy of {name}. Expected {method}={want}. Check {HISTORICAL.get(name,INPUT/name)} or place the exact file in {INPUT}. No substitute accepted.')
    print('Verified provider input:',name,local,flush=True)
    return local

# The metadata checksum is the exact supplied, audited copy, not an asserted independent upstream checksum.
model=obtain('Model.csv','sha256',MODEL_SHA,'https://ndownloader.figshare.com/files/51065297')
dep=obtain('CRISPRGeneEffect.csv','md5','6edf7ade09b9b34199210b559d4745d3','https://ndownloader.figshare.com/files/51064667')
rna=obtain('D2_Achilles_gene_dep_scores.csv','md5','0a27af7890020e90809fb7b354c8cf94','https://ndownloader.figshare.com/files/11489669')
gd=obtain('GDSC2_fitted_dose_response_27Oct23.xlsx','sha256','f950a7027be265f8a7a74220a27fd18cbd368485349bd8c2048e88bb1cd07560','https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx')
sh='860a6052f6ee58e33b8d7efa32662600b43f631e9545b5804e0f6c35b2f71547'
sanger=find_input('01_corrected_logFCs.tsv',method='sha256',want=sh)
if sanger is None:
    z=obtain('essentiality_matrices.zip','sha256','52bc7a58e39cbe8b973a82868057431f4b645c325d4994d20f11531a875c9d46')
    sanger=WORK/'01_corrected_logFCs.tsv'
    with zipfile.ZipFile(z) as f:
        names=[n for n in f.namelist() if n.endswith('/01_corrected_logFCs.tsv') or n=='01_corrected_logFCs.tsv']
        assert len(names)==1,names
        with f.open(names[0]) as a,sanger.open('wb') as b: shutil.copyfileobj(a,b)
assert digest(sanger)==sh
print('Verified provider input: 01_corrected_logFCs.tsv',sanger,flush=True)
for p in [model,dep,rna,gd,sanger]:
    target=C/'data'/p.name
    if target.exists() or target.is_symlink(): target.unlink()
    shutil.copy2(p,target)
# Original prepare_data.py verifies the principal hashes and reconstructs the exact locks.
subprocess.check_call([sys.executable,str(C/'prepare_data.py')])
for name in ['achilles','gdsc2']:
    d=np.load(C/'data'/f'{name}.npz'); ids=d['ids']; g=d['groups']; keep=~np.isin(ids,FLAGGED)
    assert len(ids)==EXPECTED[name][0] and keep.sum()==EXPECTED[name][1] and len(set(g))==EXPECTED[name][2]
    assert set(g[keep])==set(g) and min(pd.Series(g[keep]).value_counts())>=5
    assert len(set(ids))==len(ids)
    np.savez_compressed(C/'data'/f'{name}_filtered.npz',X=d['X'][keep],Y=d['Y'][keep],ids=ids[keep],groups=g[keep],xnames=d['xnames'],ynames=d['ynames'])
    print(name,len(ids),'->',keep.sum(), 'features',d['X'].shape[1],d['Y'].shape[1])

print('=== Stage 4/7 ===',flush=True)
# Reuse original CCA implementation with the smallest possible controlled patch.
# Full baseline must pass original frozen R² assertions; filtered results cannot be compared to the same assertions.
s=(R/'cca/run_cca.py').read_text()
assert s.count("d=np.load(B/'data'/f'{name}.npz')")==1
s=s.replace("d=np.load(B/'data'/f'{name}.npz')", "d=np.load(B/'data'/f'{name}{SUFFIX}.npz')")
assert s.count('if abs(got-want)>1e-7:')==1
s=s.replace('if abs(got-want)>1e-7:', 'if not SUFFIX and abs(got-want)>1e-7:')
s=s.replace("B=Path(__file__).resolve().parent;OUT=B/'results'", "B=Path(__file__).resolve().parent;OUT=B/'results';SUFFIX=''")
(C/'run_cca_sensitivity.py').write_text(s)
spec=importlib.util.spec_from_file_location('cca_sensitivity',C/'run_cca_sensitivity.py'); ca=importlib.util.module_from_spec(spec); spec.loader.exec_module(ca)
# Retain original runtime provenance. Fail if baseline scores are not reproduced.
orig={r['dataset']:r for r in json.loads((R/'cca/results/combined_summary.json').read_text())}
all_cca=[]
for condition,suffix in [('original',''),('iclac_excluded','_filtered')]:
    ca.OUT=OUT/condition/'cca'; ca.OUT.mkdir(parents=True,exist_ok=True); ca.SUFFIX=suffix
    results=[]
    with threadpool_limits(limits=2):
        for name in ['achilles','gdsc2']:
            res=ca.run_dataset(name)
            if not suffix:
                assert abs(res['heldout_mode_r'][0]-orig[name]['heldout_mode_r'][0])<1e-7,(name,'CCA baseline mismatch')
                assert abs(res['first_mode_p']-orig[name]['first_mode_p'])<1e-12,(name,'CCA null mismatch')
                old=pd.read_csv(R/'cca/results'/f'{name}_prediction_summary.csv')
                new=pd.read_csv(ca.OUT/f'{name}_prediction_summary.csv')
                merged=old.merge(new,on=['dataset','direction','model','scope'],suffixes=('_old','_new'),validate='one_to_one')
                assert len(merged)==len(old)==len(new) and np.max(np.abs(merged.R2_old-merged.R2_new))<1e-7,'Nested baseline mismatch'
            else:
                # The original script's reproduction record is a comparison, not a failure criterion for exclusions.
                res['comparison_to_original_frozen']=res.pop('reproduction')
                (ca.OUT/f'{name}_analysis_summary.json').write_text(json.dumps(res,indent=2))
            results.append(res)
    previous=0.
    for i,j in enumerate(np.argsort([r['first_mode_p'] for r in results])):
        previous=min(1.,max(previous,(2-i)*results[j]['first_mode_p']));results[j]['first_mode_p_holm']=previous
    for r in results: r['condition']=condition
    all_cca.extend(results)
    (ca.OUT/'combined_summary.json').write_text(json.dumps(results,indent=2))
print('CCA complete: original and exclusion results, both cohorts')

print('=== Stage 5/7 ===',flush=True)
# Independent fixed-rank transport and row-mean sensitivity, with original score-space training-pair null.
# Do not confuse these nulls with the CCA within-lineage coherent null.
from scipy.linalg import svd

def standardize(a,tr,te,strict=True):
    mu=np.nanmean(a[tr],0);sd=np.nanstd(a[tr],0)
    valid=np.isfinite(sd)&(sd>0)
    if strict and not valid.all(): raise ValueError('A locked feature has zero/nonfinite training SD')
    return np.nan_to_num((a[tr][:,valid]-mu[valid])/sd[valid],nan=0.),np.nan_to_num((a[te][:,valid]-mu[valid])/sd[valid],nan=0.),valid

def build_folds(x,y,g,seed,mode='raw',drive=False):
    fs=[]
    for L in sorted(set(g)):
        tr=np.flatnonzero(g!=L);te=np.flatnonzero(g==L)
        a,b,vx=standardize(x,tr,te,not drive);c,d,vy=standardize(y,tr,te,not drive)
        if drive:
            common=vx&vy
            a,b,_=standardize(x[:,common],tr,te);c,d,_=standardize(y[:,common],tr,te)
        if mode=='both_demeaned': a=a-a.mean(1,keepdims=True);b=b-b.mean(1,keepdims=True)
        if mode in ['both_demeaned','target_demeaned']: c=c-c.mean(1,keepdims=True);d=d-d.mean(1,keepdims=True)
        def fit(a,b):
            p=PCA(n_components=32,svd_solver='randomized',random_state=seed).fit(a)
            return dict(tr=p.transform(a),te=p.transform(b),full=b,components=p.components_,ztr=a,evr=p.explained_variance_ratio_)
        fs.append(dict(lineage=L,x=fit(a,b),y=fit(c,d)))
    return fs

def fixed(fs,ranks=(32,)):
    rows=[];lin=[]
    for reverse in [False,True]:
        direction='reverse' if reverse else 'forward'
        for rank in ranks:
            obs=[];oracle=[];score_sse=energy=0.; pc_sse=np.zeros(rank);pc_energy=np.zeros(rank);weights=[]
            for f in fs:
                s,t=(f['y'],f['x']) if reverse else (f['x'],f['y'])
                a,b,c,d=s['tr'][:,:rank],t['tr'][:,:rank],s['te'][:,:rank],t['te'][:,:rank]
                p=ca.ols(a,b,c); full=t['full'];mask=np.ones_like(full,dtype=bool); comp=t['components'][:rank]
                obs.append(ca.stats_full(full,p@comp,mask));oracle.append(ca.stats_full(full,d@comp,mask))
                ss=np.sum((d-p)**2);ee=np.sum(d*d); score_sse+=ss;energy+=ee
                pc_sse+=np.sum((d-p)**2,0);pc_energy+=np.sum(d*d,0);weights.append(t['evr'][:rank])
                lin.append(dict(direction=direction,rank=rank,lineage=f['lineage'],score_energy=1-ss/ee))
            r2=ca.aggregate(obs)['R2'];or2=ca.aggregate(oracle)['R2'];pos=np.maximum(1-pc_sse/pc_energy,0)*np.mean(weights,0)
            rows.append(dict(direction=direction,rank=rank,R2=r2,oracle_R2=or2,efficiency=r2/or2,score_energy=1-score_sse/energy,C4=float(pos[:4].sum()/pos.sum()) if pos.sum()>0 else None))
    return pd.DataFrame(rows),pd.DataFrame(lin)


def leading_pc_geometry(fs):
    rows=[]
    for reverse in [False,True]:
        for rt in [4,8]:
            for rs in [1,2,4,8,16,32]:
                sse=energy=0.
                for f in fs:
                    a,b=(f['y'],f['x']) if reverse else (f['x'],f['y'])
                    y=b['te'][:,:rt]; p=ca.ols(a['tr'][:,:rs],b['tr'][:,:rt],a['te'][:,:rs])
                    sse+=float(np.sum((y-p)**2));energy+=float(np.sum(y*y))
                rows.append(dict(direction='reverse' if reverse else 'forward',source_rank=rs,target_rank=rt,score_energy_recovery=1-sse/energy))
    return pd.DataFrame(rows)

def null_forward(fs,seed):
    rng=np.random.default_rng(seed);cache=[];sumy=sumy2=0.;n=0
    for f in fs:
        s,t=f['x'],f['y']; yf=t['full']; ss=float(np.sum(yf*yf));sumy+=float(yf.sum());sumy2+=ss;n+=yf.size
        h=np.column_stack([np.ones(len(s['tr'])),s['tr']]); hte=np.column_stack([np.ones(len(s['te'])),s['te']]); operator=hte@np.linalg.pinv(h)
        cache.append((operator,t['tr'],t['te'],ss))
    den=sumy2-sumy*sumy/n
    def statistic(shuffle):
        sse=0.
        for op,tt,te,ss in cache:
            p=op@(tt[rng.permutation(len(tt))] if shuffle else tt)
            sse+=ss-2*np.sum(te*p)+np.sum(p*p)
        return float(1-sse/den)
    obs=statistic(False); vals=np.array([statistic(True) for _ in range(999)])
    return dict(observed_R2=obs,p=float((1+(vals>=obs).sum())/1000),null95=float(np.quantile(vals,.95))),vals

def directionality(lin):
    p=lin[lin['rank']==32].pivot(index='lineage',columns='direction',values='score_energy');d=(p.forward-p.reverse).to_numpy();o=d.mean()
    # Chunked exact sign enumeration, nominal diagnostic because folds overlap.
    count=0
    for start in range(0,2**len(d),8192):
        nums=np.arange(start,min(start+8192,2**len(d)),dtype=np.uint64)
        signs=2*((nums[:,None]>>np.arange(len(d),dtype=np.uint64))&1).astype(float)-1
        count+=int(np.sum((signs*d).mean(1)>=o))
    return dict(mean_D=float(o),median_D=float(np.median(d)),fraction_positive=float((d>0).mean()),nominal_signflip_p=count/2**len(d))

rows=[]
with threadpool_limits(limits=2):
    for condition,suffix in [('original',''),('iclac_excluded','_filtered')]:
        for name,seed,nseed in [('achilles',20260926,20260927),('gdsc2',20260927,20260931)]:
            d=np.load(C/'data'/f'{name}{suffix}.npz'); x,y,g=d['X'],d['Y'],d['groups']
            for mode,ns in [('raw',nseed)]+([('target_demeaned',20261001),('both_demeaned',20261002)] if name=='gdsc2' else []):
                fs=build_folds(x,y,g,seed,mode); metrics,lin=fixed(fs); null,vals=null_forward(fs,ns)
                forward=float(metrics.loc[metrics.direction=='forward','R2'].iloc[0]); assert abs(forward-null['observed_R2'])<1e-7
                if not suffix:
                    if mode=='raw':
                        p=R/'cca/original_results'/('V27_0_1_PRIMARY_RESULT.json' if name=='achilles' else 'V31_PRIMARY_RESULT.json'); exp=json.loads(p.read_text()); expected={k:v['transport_R2'] for k,v in exp.items() if k in ['forward','reverse']}
                    else: expected={k:v['R2'] for k,v in json.loads((R/'source_data/V32_RESULT.json').read_text())[mode]['directions'].items()}
                    for _,v in metrics.iterrows(): assert abs(v.R2-expected[v.direction])<1e-7,(name,mode,v.direction,v.R2,expected[v.direction])
                dest=OUT/condition/'transport';dest.mkdir(parents=True,exist_ok=True)
                lin.to_csv(dest/f'{name}_{mode}_lineages.csv',index=False);pd.DataFrame({'null_R2':vals}).to_csv(dest/f'{name}_{mode}_null.csv',index=False)
                res=dict(condition=condition,dataset=name,mode=mode,n=len(g),metrics=metrics.to_dict('records'),pairing_null=null,directionality=directionality(lin))
                if mode=='raw':
                    leading_pc_geometry(fs).to_csv(dest/f'{name}_leading_pc_geometry.csv',index=False)
                if mode=='raw' and name=='gdsc2':
                    st=[]
                    for f in fs:
                        a,b=f['x'],f['y']; train=a['ztr'].mean(1,keepdims=True); test=a['full'].mean(1,keepdims=True)
                        pred=ca.ols(train,b['ztr'],test);st.append(ca.stats_full(b['full'],pred,np.ones_like(pred,dtype=bool)))
                    res['global_only_R2']=ca.aggregate(st)['R2']
                    if not suffix: assert abs(res['global_only_R2']-json.loads((R/'source_data/V32_RESULT.json').read_text())['global_only_R2'])<1e-7
                rows.append(res);print(condition,name,mode,forward,null['p'],flush=True)
                del fs
(OUT/'transport_comparison.json').write_text(json.dumps(rows,indent=2))

print('=== Stage 6/7 ===',flush=True)
# DRIVE: reconstruct original exact input from the licensed provider file.
# This separate step can be rerun if Mendeley requires manual download. No substitutions allowed.
import pyreadr,re
rd=obtain('DRIVE_ATARiS_data.rds','sha256','e4aa7dd7c54e8e7e6d032a96983915929c27d377ace4c3ce1da745e7d2f27184')
# Original v21/v24 mapping and orientation; use frozen reporter list as schema-only orientation reference.
# Orientation is independently checked by the 5,202 locked genes and exact original cohort.
lock=json.loads((R/'source_data/v21_matched_schema_lock.json').read_text()); genes=lock['reporters'];assert len(genes)==5202
old=pd.read_csv(R/'source_data/v21_same_models_matched_gene_states.csv');old=old.set_index('ModelID')
meta=pd.read_csv(model).drop_duplicates('ModelID').set_index('ModelID')
def canon(x):return str(x).strip().split(' (')[0].strip().upper()
def norm(x):return re.sub(r'[^A-Z0-9]','',str(x).upper())
res=pyreadr.read_r(str(rd));m=pd.DataFrame(max((v for v in res.values() if hasattr(v,'shape') and len(v.shape)==2),key=lambda v:v.shape[0]*v.shape[1]))
row=len(set(map(canon,m.index))&set(genes));col=len(set(map(canon,m.columns))&set(genes));assert row!=col
if row>col:m=m.T.copy()
m.columns=list(map(canon,m.columns));m=m.loc[:,~m.columns.duplicated(keep='first')]
keys={}
for mid,r in meta.iterrows():
    for k in ['StrippedCellLineName','CellLineName','CCLEName']:
        if pd.notna(r.get(k)):
            v=str(r[k]); candidates=[v]+([v.split('_')[0]] if k=='CCLEName' and '_' in v else [])
            for c in candidates:
                if norm(c): keys.setdefault(norm(c),set()).add(mid)
mapping={str(c):next(iter(keys[norm(c)])) for c in m.index if len(keys.get(norm(c),set()))==1}
m.index=m.index.astype(str);m=m.loc[list(mapping)].copy();m.index=[mapping[c] for c in m.index];m=m.loc[~m.index.duplicated(keep='first')]
depmap=pd.read_csv(dep,index_col=0);depmap.columns=list(map(canon,depmap.columns));depmap=depmap.loc[:,~depmap.columns.duplicated(keep='first')]
ids=depmap.index.intersection(m.index).intersection(meta.index);l=meta.loc[ids,'OncotreeLineage'].astype('string');ids=ids[l.notna()&(l.str.len()>0)]
assert set(ids)==set(old.index) and len(ids)==319
assert list(meta.loc[ids,'OncotreeLineage'].astype(str))==list(old.loc[ids,'lineage'])
x=depmap.loc[ids,genes].to_numpy(float);y=m.loc[ids,genes].to_numpy(float);g=meta.loc[ids,'OncotreeLineage'].astype(str).to_numpy();ids=np.asarray(ids,dtype=str)
del depmap,m,res
# Scalar is training-standardized with common fold genes, as v21. No regression on controls is required for raw broad mean.
def scalar(x,y,g):
    a=np.empty(len(g));b=np.empty(len(g))
    for L in sorted(set(g)):
        tr=np.flatnonzero(g!=L);te=np.flatnonzero(g==L)
        _,_,vx=standardize(x,tr,te,False);_,_,vy=standardize(y,tr,te,False);common=vx&vy
        _,u,_=standardize(x[:,common],tr,te);_,v,_=standardize(y[:,common],tr,te)
        a[te]=u.mean(1);b[te]=v.mean(1)
    def center(v):return v-pd.Series(v).groupby(g).transform('mean').to_numpy()
    return float(pearsonr(a,b).statistic),float(pearsonr(center(a),center(b)).statistic),a,b
base=pd.read_csv(R/'source_data/v24_oracle_normalized_transport.csv');out=[]
with threadpool_limits(limits=2):
    for condition,keep in [('original',np.ones(len(ids),bool)),('iclac_excluded',~np.isin(ids,FLAGGED))]:
        xx,yy,gg=x[keep],y[keep],g[keep]; assert len(gg)==EXPECTED['drive'][0 if condition=='original' else 1]
        rr,wr,a,b=scalar(xx,yy,gg)
        fs=build_folds(xx,yy,gg,20260926,drive=True);mt,ln=fixed(fs,(1,2,4,8,16,32))
        if condition=='original':
            assert np.max(np.abs(a-old.loc[ids,'depmap_broad'].to_numpy()))<1e-7
            assert np.max(np.abs(b-old.loc[ids,'drive_broad'].to_numpy()))<1e-7
            for _,r in mt.iterrows():
                label='DepMap_to_DRIVE' if r.direction=='forward' else 'DRIVE_to_DepMap'
                e=base[(base.direction==label)&(base['rank']==r['rank'])].iloc[0]
                assert abs(r.R2-e.transport_R2)<1e-7,(label,r['rank'],r.R2,e.transport_R2)
        out.append(dict(condition=condition,n=len(gg),lineages=len(set(gg)),scalar_r=rr,scalar_within_lineage_r=wr,rank_metrics=mt.to_dict('records')))
        print(condition,len(gg),'scalar',rr,'within',wr,flush=True)
        del fs
(OUT/'drive_comparison.json').write_text(json.dumps(out,indent=2))

print('=== Stage 7/7 ===',flush=True)
# Final comparison, audit trail and private report ZIP. Only generated summaries/tables, never raw matrices.
# Stop on an incomplete run. No success claim if any preceding cell failed.
assert (OUT/'transport_comparison.json').is_file() and (OUT/'drive_comparison.json').is_file()
assert len(all_cca)==4 and len(rows)==8 and len(out)==2
import sklearn,scipy,importlib.metadata as im
summary=[]
for q in all_cca:
    summary.append(dict(condition=q['condition'],dataset=q['dataset'],endpoint='CCA leading r',value=q['heldout_mode_r'][0],p=q['first_mode_p_holm']))
    frame=pd.read_csv(OUT/q['condition']/'cca'/f"{q['dataset']}_prediction_summary.csv")
    for _,r in frame.iterrows():summary.append(dict(condition=q['condition'],dataset=q['dataset'],endpoint=f"{r.model}:{r.direction}:{r.scope}:R2",value=r.R2,p=None))
for q in rows:
    for m in q['metrics']:summary.append(dict(condition=q['condition'],dataset=q['dataset'],endpoint=f"{q['mode']}:{m['direction']}:R2",value=m['R2'],p=q['pairing_null']['p'] if m['direction']=='forward' else None))
    if 'global_only_R2' in q:summary.append(dict(condition=q['condition'],dataset=q['dataset'],endpoint='global_only:R2',value=q['global_only_R2'],p=None))
for q in out:
    for k in ['scalar_r','scalar_within_lineage_r']:summary.append(dict(condition=q['condition'],dataset='drive',endpoint=k,value=q[k],p=None))
    for m in q['rank_metrics']:summary.append(dict(condition=q['condition'],dataset='drive',endpoint=f"rank{m['rank']}:{m['direction']}:R2",value=m['R2'],p=None))
pd.DataFrame(summary).to_csv(OUT/'all_endpoints_long.csv',index=False)
tab=pd.DataFrame(summary).pivot(index=['dataset','endpoint'],columns='condition',values='value').reset_index();tab['delta_excluded_minus_original']=tab.iclac_excluded-tab.original;tab.to_csv(OUT/'comparison.csv',index=False)
(OUT/'run_manifest.json').write_text(json.dumps(dict(status='COMPLETE',analysis='retrospective ICLAC all-match exclusion',archive_sha256=ARCHIVE_SHA,audit_sha256=AUDIT_SHA,flagged_count=len(FLAGGED),expected_cohorts=EXPECTED,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,pyreadr=im.version('pyreadr'),patched_cca_sha256=digest(C/'run_cca_sensitivity.py'),input_hashes={p.name:digest(p) for p in [model,dep,rna,gd,sanger,rd]}),indent=2))
files=sorted(p for p in OUT.rglob('*') if p.is_file() and p.name!='SHA256SUMS.json')
(OUT/'SHA256SUMS.json').write_text(json.dumps({str(p.relative_to(OUT)):digest(p) for p in files},indent=2))
zip_path=WORK.parent/'ICLAC_Exclusion_Private_Results.zip'
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.rglob('*')):
        if p.is_file(): z.write(p,p.relative_to(OUT))
print(tab.to_string(index=False));print('COMPLETE:',zip_path)
# In Colab: from google.colab import files; files.download(str(zip_path))
print('All sensitivity stages finished; output checksum:',digest(zip_path),flush=True)

from pathlib import Path
import hashlib, json, re
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent
D=BASE/'data'; L=BASE/'locks'

def norm(x): return re.sub(r'[^A-Z0-9]','',str(x).upper())
def canon(x): return str(x).strip().split(' (')[0].strip().upper()
def norm_id(x):
    if pd.isna(x): return None
    try:
        v=float(x)
        if np.isfinite(v) and v.is_integer(): return str(int(v))
    except (ValueError,TypeError): pass
    return str(x).strip()

def canonical(d):
    d=d.copy(); d.columns=[canon(x) for x in d.columns]
    return d.loc[:,~d.columns.duplicated(keep='first')]

def digest(p,method):
    h=hashlib.new(method)
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    return h.hexdigest()

def run():
    checks={'CRISPRGeneEffect.csv':('md5','6edf7ade09b9b34199210b559d4745d3'),
            'D2_Achilles_gene_dep_scores.csv':('md5','0a27af7890020e90809fb7b354c8cf94'),
            '01_corrected_logFCs.tsv':('sha256','860a6052f6ee58e33b8d7efa32662600b43f631e9545b5804e0f6c35b2f71547')}
    verified={}
    for name,(method,want) in checks.items():
        actual=digest(D/name,method);assert actual==want,(name,actual,want)
        verified[name]={method:actual,'bytes':(D/name).stat().st_size}
    verified['GDSC2_fitted_dose_response_27Oct23.xlsx']={'sha256':digest(D/'GDSC2_fitted_dose_response_27Oct23.xlsx','sha256')}
    (BASE/'results/input_hashes.json').write_text(json.dumps(verified,indent=2))
    model=pd.read_csv(D/'Model.csv');meta=model.drop_duplicates('ModelID').set_index('ModelID')
    keys={}
    for _,r in model.iterrows():
        mid=str(r.ModelID); kk={norm(mid)}
        for c in ['StrippedCellLineName','CellLineName','CCLEName']:
            if c in r and pd.notna(r[c]):
                kk.add(norm(r[c]))
                if c=='CCLEName' and '_' in str(r[c]):kk.add(norm(str(r[c]).split('_')[0]))
        for k in kk:
            if k:keys.setdefault(k,set()).add(mid)
    def map_index(d):
        mapping={}
        for raw in d.index.astype(str):
            ids=keys.get(norm(raw),set())
            if raw in meta.index:mapping[raw]=raw
            elif len(ids)==1:mapping[raw]=next(iter(ids))
        d=d.loc[list(mapping)].copy();d.index=[mapping[x] for x in d.index]
        return d.loc[~d.index.duplicated(keep='first')]
    def save(name,x,y,lock):
        ids=lock.index.astype(str).tolist();x=x.loc[ids];y=y.loc[ids]
        np.savez_compressed(D/(name+'.npz'),X=x.to_numpy(float),Y=y.to_numpy(float),
            ids=np.array(ids,dtype=str),groups=np.asarray(lock.OncotreeLineage.astype(str),dtype=str),
            xnames=np.asarray(x.columns,dtype=str),ynames=np.asarray(y.columns,dtype=str))
        print(name,x.shape,y.shape,'missing',x.isna().mean().mean(),y.isna().mean().mean(),flush=True)
    lock=pd.read_csv(L/'v27_0_1_model_lineage_lock.csv',index_col=0)
    genes=pd.read_csv(L/'v27_0_1_reporter_gene_lock.csv').gene.tolist()
    dep=canonical(pd.read_csv(D/'CRISPRGeneEffect.csv',index_col=0))
    rna=map_index(canonical(pd.read_csv(D/'D2_Achilles_gene_dep_scores.csv',index_col=0).T))
    save('achilles',dep[genes],rna[genes],lock)
    del dep,rna
    source=map_index(canonical(pd.read_csv(D/'01_corrected_logFCs.tsv',sep='\t',index_col=0).T))
    sm={};cm={}
    for _,r in model.iterrows():
        if pd.notna(r.get('SangerModelID')):sm.setdefault(str(r.SangerModelID).strip(),set()).add(str(r.ModelID))
        if pd.notna(r.get('COSMICID')):cm.setdefault(norm_id(r.COSMICID),set()).add(str(r.ModelID))
    print('Reading GDSC workbook',flush=True)
    hdr=pd.read_excel(D/'GDSC2_fitted_dose_response_27Oct23.xlsx',nrows=0).columns
    cols=[c for c in ['COSMIC_ID','CELL_LINE_NAME','SANGER_MODEL_ID','DRUG_ID','DRUG_NAME','LN_IC50'] if c in hdr]
    gd=pd.read_excel(D/'GDSC2_fitted_dose_response_27Oct23.xlsx',usecols=cols)
    def maprow(r):
        ids=set()
        if pd.notna(r.get('SANGER_MODEL_ID')):ids|=sm.get(str(r.SANGER_MODEL_ID).strip(),set())
        if pd.notna(r.get('COSMIC_ID')):ids|=cm.get(norm_id(r.COSMIC_ID),set())
        if pd.notna(r.get('CELL_LINE_NAME')):ids|=keys.get(norm(r.CELL_LINE_NAME),set())
        return next(iter(ids)) if len(ids)==1 else None
    # Mapping uses identifiers only; cache unique identifier combinations.
    idcols=[c for c in ['COSMIC_ID','CELL_LINE_NAME','SANGER_MODEL_ID'] if c in gd]
    ids=gd[idcols].drop_duplicates().copy();ids['ModelID']=ids.apply(maprow,axis=1)
    gd=gd.merge(ids,on=idcols,how='left',validate='many_to_one')
    gd['DRUG_KEY']=gd.DRUG_ID.map(norm_id)
    lock=pd.read_csv(L/'v31_MODEL_LINEAGE_LOCK.csv',index_col=0)
    genes=pd.read_csv(L/'v31_SOURCE_GENE_LOCK.csv').gene.tolist()
    drugs=pd.read_csv(L/'v31_TARGET_DRUG_LOCK.csv',dtype=str).DRUG_KEY.tolist()
    gd=gd[gd.ModelID.isin(lock.index)&gd.DRUG_KEY.isin(drugs)]
    target=gd.pivot_table(index='ModelID',columns='DRUG_KEY',values='LN_IC50',aggfunc='median').reindex(index=lock.index,columns=drugs)
    save('gdsc2',source[genes],target,lock)

if __name__=='__main__':run()

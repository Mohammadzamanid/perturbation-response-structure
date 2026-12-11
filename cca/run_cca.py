"""Retrospective supplementary CCA analysis; see analysis_plan.md.

Run with the bundled Python runtime. Raw/processed inputs remain local;
the reproducibility package includes code, locks and result tables.
"""
from pathlib import Path
import json, time, hashlib, platform
import numpy as np
import pandas as pd
import scipy, sklearn
from scipy.linalg import eigh, svd
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits

B=Path(__file__).resolve().parent;OUT=B/'results'
KS=[0,1,2,4,8,16,32];ALPHAS=[0.,.1,.5,.9]
N_PERM=999

def invsqrt(c):
    e,v=eigh(c); tol=max(e[-1]*1e-12,1e-14)
    if e[0]<=tol:raise ValueError(f'Singular retained score covariance {e[0]}')
    return (v/np.sqrt(e))@v.T

def cca_weights(x,y,a=0.):
    xc=x-x.mean(0);yc=y-y.mean(0);n=len(x)
    cxx=xc.T@xc/n;cyy=yc.T@yc/n;cxy=xc.T@yc/n
    wx=invsqrt((1-a)*cxx+a*np.trace(cxx)/len(cxx)*np.eye(len(cxx)))
    wy=invsqrt((1-a)*cyy+a*np.trace(cyy)/len(cyy)*np.eye(len(cyy)))
    u,s,vt=svd(wx@cxy@wy,full_matrices=False)
    return wx@u,wy@vt.T,s

def ols(x,y,xt):
    coef=np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))@y
    return np.column_stack([np.ones(len(xt)),xt])@coef

def preprocess(a,tr,te,seed):
    mu=np.nanmean(a[tr],0);sd=np.nanstd(a[tr],axis=0,ddof=0)
    sd=np.where(np.isfinite(sd)&(sd>0),sd,1.)
    atr=np.nan_to_num((a[tr]-mu)/sd,nan=0.);ate=np.nan_to_num((a[te]-mu)/sd,nan=0.)
    p=PCA(n_components=32,svd_solver='randomized',random_state=seed).fit(atr)
    return {'tr':p.transform(atr),'te':p.transform(ate),'full':ate,
            'components':p.components_,'mask':np.isfinite(a[te])}

def fold(x,y,tr,te,seed):
    return {'x':preprocess(x,tr,te,seed),'y':preprocess(y,tr,te,seed),'train':tr,'test':te}

def cpredict(x,y,xt,k,alpha):
    if k==0:return np.tile(y.mean(0),(len(xt),1))
    w,_,_=cca_weights(x,y,alpha)
    return ols(x@w[:,:k],y,xt@w[:,:k])

def nested_candidates(inner,reverse):
    c_err={(k,a):0. for k in KS for a in (ALPHAS if k else [0.])}
    p_err={k:0. for k in KS}
    for f in inner:
        src,tgt=(f['y'],f['x']) if reverse else (f['x'],f['y'])
        x,y,xt,yt=src['tr'],tgt['tr'],src['te'],tgt['te']
        for k in KS:p_err[k]+=float(np.sum((yt-ols(x[:,:k],y,xt[:,:k]))**2))
        c_err[(0,0.)]+=float(np.sum((yt-y.mean(0))**2))
        for a in ALPHAS:
            w,_,_=cca_weights(x,y,a)
            z=x@w;zt=xt@w
            for k in KS[1:]:c_err[k,a]+=float(np.sum((yt-ols(z[:,:k],y,zt[:,:k]))**2))
    cm=min(c_err.values());pm=min(p_err.values())
    # Stable numerical tie rule: retain the simpler candidate.
    ck=min([key for key,v in c_err.items() if v<=cm+1e-10*max(1,cm)])
    pk=min([key for key,v in p_err.items() if v<=pm+1e-10*max(1,pm)])
    return ck,pk,c_err,p_err

def within_stats(u,v):
    u=u-u.mean(0);v=v-v.mean(0)
    return np.sum(u*v,0),np.sum(u*u,0),np.sum(v*v,0)

def r_from_stats(st):
    a=np.array(st).sum(0)
    return a[0]/np.sqrt(a[1]*a[2])

def stats_full(y,p,mask):
    q=y[mask];z=p[mask]
    return {'sse':float(np.sum((q-z)**2)),'sum':float(q.sum()),'ss':float(np.sum(q*q)),'n':q.size}

def aggregate(rows):
    n=sum(r['n'] for r in rows);ss=sum(r['ss'] for r in rows);su=sum(r['sum'] for r in rows);sse=sum(r['sse'] for r in rows)
    sst=ss-su*su/n
    return {'R2':1-sse/sst,'normalized_squared_error':sse/sst,'SSE':sse,'SST':sst,'n_entries':n}

def run_dataset(name):
    begin=time.time();d=np.load(B/'data'/f'{name}.npz')
    x,y,g,ids=d['X'],d['Y'],d['groups'],d['ids']
    seed=20260926 if name=='achilles' else 20260927
    folds=[];selection=[];predrows=[];scores=[];metricrows=[];geometry=[];tuning=[]
    maxeq=0.;maxeq4=0.;whiten_error=0.
    for lineage in sorted(set(g)):
        te=np.flatnonzero(g==lineage);tr=np.flatnonzero(g!=lineage)
        f=fold(x,y,tr,te,seed);f['lineage']=lineage;folds.append(f)
        w,v,s=cca_weights(f['x']['tr'],f['y']['tr'])
        z=f['x']['tr']@w;zz=f['y']['tr']@v
        whiten_error=max(whiten_error,float(np.max(np.abs(np.cov(z,rowvar=False,bias=True)-np.eye(32)))),float(np.max(np.abs(np.cov(zz,rowvar=False,bias=True)-np.eye(32)))))
        u=f['x']['te']@w[:,:4];vv=f['y']['te']@v[:,:4]
        f['assoc_stats']=within_stats(u,vv)
        for j in range(4):
            c=within_stats(u[:,j:j+1],vv[:,j:j+1]);rf=float(r_from_stats([c])[0])
            scores.append({'dataset':name,'lineage':lineage,'mode':j+1,'training_rho':float(s[j]),'test_within_lineage_r':rf,'n_test':len(te)})
            for i,mid in enumerate(ids[te]):predrows.append({'dataset':name,'lineage':lineage,'ModelID':mid,'mode':j+1,'source_score':float(u[i,j]),'target_score':float(vv[i,j])})
        # Preprocessing is refitted inside every inner split. Both directions share only these unsupervised caches.
        inner=[]
        for itr,ite in GroupKFold(n_splits=4).split(tr,groups=g[tr]):inner.append(fold(x,y,tr[itr],tr[ite],seed))
        for reverse in [False,True]:
            direction='reverse' if reverse else 'forward'
            src,tgt=(f['y'],f['x']) if reverse else (f['x'],f['y'])
            sx,sy,tx,ty=src['tr'],tgt['tr'],src['te'],tgt['te']
            (k,alpha),pk,ce,pe=nested_candidates(inner,reverse)
            selection.append({'dataset':name,'lineage':lineage,'direction':direction,'CCA_k':k,'CCA_alpha':alpha,'PCA_source_rank':pk,'n_train':len(tr),'n_test':len(te)})
            for (kk,aa),err in ce.items():tuning.append({'dataset':name,'lineage':lineage,'direction':direction,'model':'CCA','k':kk,'alpha':aa,'inner_SSE':err})
            for kk,err in pe.items():tuning.append({'dataset':name,'lineage':lineage,'direction':direction,'model':'PCA','k':kk,'alpha':0,'inner_SSE':err})
            pp=ols(sx,sy,tx);allcca=cpredict(sx,sy,tx,32,0.)
            maxeq=max(maxeq,float(np.max(np.abs(pp-allcca))))
            predictions={'frozen_OLS32':pp,'nested_PCA':ols(sx[:,:pk],sy,tx[:,:pk]),'nested_CCA':cpredict(sx,sy,tx,k,alpha)}
            for label,p in predictions.items():
                pf=p@tgt['components']
                for scope,mask in [('all_entries',np.ones_like(tgt['mask'])),('observed_entries',tgt['mask'])]:
                    r=stats_full(tgt['full'],pf,mask)
                    metricrows.append({'dataset':name,'direction':direction,'lineage':lineage,'model':label,'scope':scope,**r})
            p4=ols(sx,sy[:,:4],tx);p44=ols(sx[:,:4],sy[:,:4],tx[:,:4]);c4=cpredict(sx,sy[:,:4],tx,4,0.)
            maxeq4=max(maxeq4,float(np.max(np.abs(p4-c4))))
            for label,p in [('leading_PCA4',p44),('source_PCA32',p4),('CCA4',c4)]:
                geometry.append({'dataset':name,'direction':direction,'lineage':lineage,'model':label,'SSE':float(np.sum((ty[:,:4]-p)**2)),'energy':float(np.sum(ty[:,:4]**2))})
        del inner
        print(name,lineage,'done',round(time.time()-begin,1),'seconds',flush=True)
    # Pooled original scores must reproduce stored frozen outputs before proceeding to inference.
    df=pd.DataFrame(metricrows);summary=[]
    for (direction,model,scope),part in df.groupby(['direction','model','scope']):
        summary.append({'dataset':name,'direction':direction,'model':model,'scope':scope,**aggregate(part.to_dict('records'))})
    frozen_path=B/'original_results'/('V27_0_1_PRIMARY_RESULT.json' if name=='achilles' else 'V31_PRIMARY_RESULT.json')
    expected=json.loads(frozen_path.read_text())
    repro={}
    for dr in ['forward','reverse']:
        got=next(a['R2'] for a in summary if a['direction']==dr and a['model']=='frozen_OLS32' and a['scope']=='all_entries')
        want=expected[dr]['transport_R2'];repro[dr]={'expected':want,'reproduced':got,'difference':got-want}
        if abs(got-want)>1e-7:raise AssertionError((name,dr,'Frozen score mismatch',got,want))
    assert maxeq<1e-7 and maxeq4<1e-7 and whiten_error<1e-8,(maxeq,maxeq4,whiten_error)
    pd.DataFrame(summary).to_csv(OUT/f'{name}_prediction_summary.csv',index=False)
    for label,rows in [('fold_prediction_statistics',metricrows),('nested_selection',selection),('inner_tuning',tuning),('canonical_modes',scores),('heldout_canonical_scores',predrows),('target4_geometry',geometry)]:
        pd.DataFrame(rows).to_csv(OUT/f'{name}_{label}.csv',index=False)
    observed=r_from_stats([f['assoc_stats'] for f in folds])
    rng=np.random.default_rng(20261030);null=[]
    # Inverse global-to-fold maps allow the SAME whole-universe permutation in every outer fold.
    for f in folds:
        f['tr_inv']=np.full(len(g),-1,int);f['tr_inv'][f['train']]=np.arange(len(f['train']))
        f['te_inv']=np.full(len(g),-1,int);f['te_inv'][f['test']]=np.arange(len(f['test']))
        f['wx']=invsqrt(np.cov(f['x']['tr'],rowvar=False,bias=True))
        f['wy']=invsqrt(np.cov(f['y']['tr'],rowvar=False,bias=True))
    for b in range(N_PERM):
        perm=np.arange(len(g))
        for lineage in sorted(set(g)):
            ii=np.flatnonzero(g==lineage);perm[ii]=rng.permutation(ii)
        st=[]
        for f in folds:
            xx=f['x']['tr'];yy=f['y']['tr'][f['tr_inv'][perm[f['train']]]]
            cx=xx-xx.mean(0);cy=yy-yy.mean(0)
            u,s,vt=svd(f['wx']@(cx.T@cy/len(cx))@f['wy'],full_matrices=False)
            a=f['x']['te']@f['wx']@u[:,:1]
            yp=f['y']['te'][f['te_inv'][perm[f['test']]]]
            bb=yp@f['wy']@vt.T[:,:1]
            st.append(within_stats(a,bb))
        null.append(float(r_from_stats(st)[0]))
        if (b+1)%200==0:print(name,'permutations',b+1,flush=True)
    p=(1+np.sum(np.array(null)>=observed[0]))/(N_PERM+1)
    pd.DataFrame({'permutation':np.arange(1,N_PERM+1),'leading_mode_r':null}).to_csv(OUT/f'{name}_CCA_null.csv',index=False)
    result={'dataset':name,'n_models':len(g),'n_lineages':len(set(g)),'source_features':x.shape[1],'target_features':y.shape[1],
            'source_missing_fraction':float(np.mean(~np.isfinite(x))),'target_missing_fraction':float(np.mean(~np.isfinite(y))),
            'heldout_mode_r':observed.tolist(),'first_mode_p':float(p),'null_95':float(np.quantile(null,.95)),
            'null_99':float(np.quantile(null,.99)),'reproduction':repro,
            'max_all32_CCA_OLS_prediction_difference':maxeq,'max_target4_CCA_OLS_prediction_difference':maxeq4,
            'max_whitening_error':whiten_error,'elapsed_seconds':time.time()-begin}
    (OUT/f'{name}_analysis_summary.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2),flush=True)
    return result

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resume',action='store_true',help='Reuse completed dataset summaries; use only with unchanged code, plan and data.')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    manifest={'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'sklearn':sklearn.__version__,
              'python':platform.python_version(),'plan_sha256':hashlib.sha256((B/'analysis_plan.md').read_bytes()).hexdigest()}
    (OUT/'runtime_manifest.json').write_text(json.dumps(manifest,indent=2))
    with threadpool_limits(limits=2):
        results=[]
        for name in ['achilles','gdsc2']:
            f=OUT/f'{name}_analysis_summary.json'
            results.append(json.loads(f.read_text()) if args.resume and f.exists() else run_dataset(name))
    order=np.argsort([r['first_mode_p'] for r in results]);previous=0.
    for i,j in enumerate(order):
        adj=min(1.,max(previous,(len(results)-i)*results[j]['first_mode_p']));results[j]['first_mode_p_holm']=adj;previous=adj
    (OUT/'combined_summary.json').write_text(json.dumps(results,indent=2))

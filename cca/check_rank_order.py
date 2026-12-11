"""Check whether ascending versus descending rank evaluation changes predictions.

This is an implementation-order check, not a low-eigenvalue-first analysis.
"""
from pathlib import Path
import json
import numpy as np
from threadpoolctl import threadpool_limits
from run_cca import fold, ols

B=Path(__file__).resolve().parent
rows=[]
with threadpool_limits(limits=2):
    for name in ['achilles','gdsc2']:
        d=np.load(B/'data'/f'{name}.npz');x,y,g=d['X'],d['Y'],d['groups']
        seed=20260926 if name=='achilles' else 20260927
        maximum=0.;comparisons=0
        for group in sorted(set(g)):
            tr=np.flatnonzero(g!=group);te=np.flatnonzero(g==group)
            f=fold(x,y,tr,te,seed)
            for src,tgt in [(f['x'],f['y']),(f['y'],f['x'])]:
                first={r:ols(src['tr'][:,:r],tgt['tr'][:,:r],src['te'][:,:r]) for r in [1,2,4,8,16,32]}
                for r in [32,16,8,4,2,1]:
                    second=ols(src['tr'][:,:r],tgt['tr'][:,:r],src['te'][:,:r])
                    maximum=max(maximum,float(np.max(np.abs(first[r]-second))))
                    comparisons+=1
        assert maximum<1e-12
        rows.append({'dataset':name,'fold_direction_rank_comparisons':comparisons,'max_prediction_difference':maximum})
(B/'results'/'rank_order_validation.json').write_text(json.dumps(rows,indent=2))
print(json.dumps(rows,indent=2))

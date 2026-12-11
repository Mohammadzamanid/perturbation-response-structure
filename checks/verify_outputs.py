from pathlib import Path
import json, hashlib, itertools
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]; S=R/"source_data"; C=R/"cca"
def rd(name):return json.loads((S/name).read_text())
def df(name):return pd.read_csv(S/name)
def nullcheck(f,col,obs):
 a=df(f)[col].to_numpy();return {'n':len(a),'p':float((1+(a>=obs).sum())/(len(a)+1)),'max':float(max(a)),'observed':float(obs)}
def folds(file,score,fwd,rev):
 a=df(file).pivot(index='lineage',columns='direction',values=score);d=(a[fwd]-a[rev]).to_numpy(); obs=d.mean(); signs=np.asarray(list(itertools.product([-1,1],repeat=len(d))),dtype=np.int8); vals=signs@d/len(d)
 # floating-point comparison tolerance so observed assignment always included
 p=float(np.mean(vals>=obs-1e-14));return {'n':len(d),'positive':int((d>0).sum()),'median':float(np.median(d)),'mean':float(obs),'q25':float(np.quantile(d,.25)),'q75':float(np.quantile(d,.75)),'min':float(min(d)),'max':float(max(d)),'enumerated_nominal_p':p}
A=rd('V27_0_1_PRIMARY_RESULT.json');G=rd('V31_PRIMARY_RESULT.json');V=rd('V32_RESULT.json')
checks={}
for label,rec,prot in [('v27',A,'FROZEN_EXTERNAL_VALIDATION_PROTOCOL_ACHILLES_RNAI_v27.txt'),('v31',G,'FROZEN_SANGER_TO_GDSC2_PROTOCOL_v31.txt')]:
 assert rec['primary_pass'] and all(rec['criteria'].values());assert hashlib.sha256((R/'historical/protocols'/prot).read_bytes()).hexdigest()==rec['protocol_sha256'];checks[label]={'protocol_verified':True,'archived_primary_criteria_all_true':True}
checks['v27'].update(nullcheck('v27_0_1_forward_pairing_null.csv','forward_null_R2',A['forward']['transport_R2']));checks['v27']['lineage']=folds('v27_0_1_primary_lineage_results.csv','score_energy_recovery','DepMap_to_AchillesRNAi','AchillesRNAi_to_DepMap')
checks['v31'].update(nullcheck('v31_FORWARD_pairing_null.csv','null_R2',G['forward']['transport_R2']));checks['v31']['lineage']=folds('v31_PRIMARY_lineage_results.csv','score_energy_recovery','SangerCRISPR_to_GDSC2','GDSC2_to_SangerCRISPR')
for mode in ['target_demeaned','both_demeaned']:
 checks[mode]=nullcheck(f'v32_{mode}_pairing_null.csv','null_R2',V[mode]['directions']['forward']['R2']);checks[mode]['lineage']=folds(f'v32_{mode}_lineage.csv','score_energy','forward','reverse')
state=df('v21_same_models_matched_gene_states.csv');sp=df('v21_matched_gene_split_half.csv');checks['v21']={'r':float(state.depmap_broad.corr(state.drive_broad)),'split_half_median':sp.median().to_dict(),'split_half_IQR':{col:[float(sp[col].quantile(.25)),float(sp[col].quantile(.75))] for col in sp.columns},'within_lineage_cluster_bootstrap_CI':rd('v21_primary_operator_alignment.json')['within_lineage_cluster_bootstrap_ci']}
for cohort in ['achilles','gdsc2']:
 tab=pd.read_csv(C/'results'/f'{cohort}_heldout_canonical_scores.csv'); null=pd.read_csv(C/'results'/f'{cohort}_CCA_null.csv');rs=[]
 for mode in range(1,5):
  t=tab[tab['mode']==mode]; z=t[['source_score','target_score']]-t.groupby('lineage')[['source_score','target_score']].transform('mean');rs.append(float(z.source_score.corr(z.target_score)))
 res=json.loads((C/'results'/f'{cohort}_analysis_summary.json').read_text()); assert np.allclose(rs,res['heldout_mode_r'],atol=1e-10)
 p=float((1+(null.leading_mode_r>=rs[0]).sum())/(len(null)+1));checks[cohort]={'r_modes':rs,'p':p,'n_permutations':len(null),'max_null_r':float(null.leading_mode_r.max())}
 for direction in ['forward','reverse']:
  gg=pd.read_csv(C/'results'/f'{cohort}_prediction_summary.csv'); g=gg[(gg.direction==direction)&(gg.model=='frozen_OLS32')&(gg.scope=='all_entries')].iloc[0]; expected=(A if cohort=='achilles' else G)[direction]['transport_R2'];assert abs(g.R2-expected)<1e-12
 checks[cohort]['archived_frozen_score_control_pass']=True
for dataset,file in [('v27','v27_0_1_forward_per_component.csv'),('v31','v31_SECONDARY_forward_per_PC.csv')]:
 x=df(file); pos=x.positive_transport_weight;checks[dataset]['C4']=float(pos.iloc[:4].sum()/pos.sum());checks[dataset]['C8']=float(pos.iloc[:8].sum()/pos.sum())
expected=json.loads((R/'checks/verified_statistics.json').read_text())
def compare(x,y):
 if isinstance(x,dict):
  assert x.keys()==y.keys()
  for k in x: compare(x[k],y[k])
 elif isinstance(x,list):
  assert len(x)==len(y)
  for a,b in zip(x,y): compare(a,b)
 elif isinstance(x,(int,float)): assert np.isclose(x,y,rtol=1e-10,atol=1e-12),(x,y)
 else: assert x==y
compare(checks,expected)
print('PASS: archived protocols, primary controls, nulls, lineage comparisons, concentration and CCA score checks')

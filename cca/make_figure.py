from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=Path(__file__).resolve().parent;R=B/'results';O=B/'deliverables'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(11,8.2),layout='constrained')
summary=json.loads((R/'combined_summary.json').read_text())
for ax,res,label in zip(axs[0],summary,['a','b']):
    n=pd.read_csv(R/(res['dataset']+'_CCA_null.csv')).leading_mode_r
    ax.hist(n,bins=30,color='#bbc7d3',edgecolor='white',linewidth=.4)
    obs=res['heldout_mode_r'][0];ax.axvline(obs,color='#116a64',lw=2)
    ax.set_title('CRISPR and '+('Achilles RNAi' if res['dataset']=='achilles' else 'GDSC2 drugs'))
    ax.set_xlabel('Held-out leading canonical association r');ax.set_ylabel('Permutation count')
    ax.text(.97,.96,f'Observed r = {obs:.3f}\nHolm-adjusted P = {res["first_mode_p_holm"]:.3f}',ha='right',va='top',transform=ax.transAxes,fontsize=10,bbox={'facecolor':'white','edgecolor':'none','alpha':.95,'pad':2})
    ax.set_xlim(min(-.2,n.min()-.03),max(.7,obs+.05));ax.text(-.13,1.08,label,weight='bold',size=15,transform=ax.transAxes)
ax=axs[1,0];labels=['Achilles\nforward','Achilles\nreverse','GDSC2\nforward','GDSC2\nreverse'];xx=np.arange(4)
models=[('frozen_OLS32','Frozen OLS 32','#3d6184'),('nested_PCA','Nested PCA','#c78534'),('nested_CCA','Nested CCA','#116a64')]
for i,(model,label,color) in enumerate(models):
    vals=[]
    for name in ['achilles','gdsc2']:
        d=pd.read_csv(R/(name+'_prediction_summary.csv'))
        for dr in ['forward','reverse']:vals.append(d[(d.model==model)&(d.direction==dr)&(d.scope=='all_entries')].R2.iloc[0])
    ax.bar(xx+(i-1)*.24,vals,width=.23,label=label,color=color)
ax.axhline(0,color='#666666',lw=.7);ax.set_xticks(xx,labels);ax.set_ylabel('Pooled held-out full-profile R²');ax.set_title('CCA does not uniformly improve prediction');ax.legend(frameon=False,fontsize=8.5,loc='lower left');ax.text(-.13,1.08,'c',weight='bold',size=15,transform=ax.transAxes)
ax=axs[1,1];xx=np.arange(2)
for i,(model,label,color) in enumerate([('leading_PCA4','4 leading source PCs','#c78534'),('source_PCA32','32 source PCs','#3d6184'),('CCA4','4 canonical source scores','#116a64')]):
    vals=[]
    for name in ['achilles','gdsc2']:
        d=pd.read_csv(R/(name+'_target4_geometry.csv'));d=d[(d.direction=='forward')&(d.model==model)]
        vals.append(1-d.SSE.sum()/d.energy.sum())
    ax.bar(xx+(i-1)*.24,vals,width=.23,label=label,color=color)
ax.set_xticks(xx,['Achilles','GDSC2']);ax.set_ylim(-.045,.36);ax.axhline(0,color='#666666',lw=.7)
ax.set_ylabel('Recovery of four target PCs');ax.set_title('Predictive dimension depends on the basis');ax.legend(frameon=False,fontsize=8.2,loc='upper right');ax.text(-.13,1.08,'d',weight='bold',size=15,transform=ax.transAxes)
fig.savefig(O/'Figure_5_CCA_validation.png',dpi=300)
fig.savefig(O/'Figure_5_CCA_validation.pdf')

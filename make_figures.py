"""Recreate data panels from archived outputs; never refit or select models."""
from pathlib import Path
import json, subprocess, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
R=Path(__file__).resolve().parent; S=R/'source_data'; O=R/'figures'; O.mkdir(exist_ok=True)
def df(n): return pd.read_csv(S/n)
def js(n): return json.loads((S/n).read_text())
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
colors=['#2c627c','#be793c']; ranks=[1,2,4,8,16,32]
A=js('V27_0_1_PRIMARY_RESULT.json'); G=js('V31_PRIMARY_RESULT.json'); V=js('V32_RESULT.json')
def make(name,funcs,wide=False):
 fig,axs=plt.subplots(1,len(funcs),figsize=(11 if wide else 10,4.7),layout='constrained'); axs=np.atleast_1d(axs)
 for i,(ax,f) in enumerate(zip(axs,funcs)):
  f(ax); ax.set_title(chr(97+i),loc='left',fontweight='bold')
 for ext in ['png','pdf']: fig.savefig(O/f'{name}.{ext}',dpi=300)
 plt.close(fig)
def rankplot(ax,d,x,y,group,labels=None):
 for i,(key,t) in enumerate(d.groupby(group,sort=False)):
  t=t.sort_values(x);ax.plot(t[x],t[y],'-o',label=labels[i] if labels else str(key),color=colors[i%2],ms=4)
 ax.set_xscale('log',base=2);ax.set_xticks(ranks,ranks);ax.axhline(0,color='gray',lw=.8);ax.legend(frameon=False,fontsize=8)
def scatter(ax):
 x=df('v21_same_models_matched_gene_states.csv');ax.scatter(x.depmap_broad,x.drive_broad,s=12,alpha=.6,color=colors[0]);ax.set(xlabel='CRISPR broad susceptibility',ylabel='DRIVE RNAi broad susceptibility');ax.text(.04,.94,'r = 0.054',transform=ax.transAxes,va='top')
def rank1(ax):
 rankplot(ax,df('v24_oracle_normalized_transport.csv'),'rank','transport_efficiency','direction',['CRISPR to RNAi','RNAi to CRISPR']);ax.set(xlabel='Leading PC rank',ylabel='Oracle-normalized efficiency')
def bars(ax,rec,key,lab):
 vals=[rec[x][key] for x in ['forward','reverse']];ax.bar(lab,vals,color=colors);ax.axhline(0,color='gray',lw=.7);ax.set_ylabel('Oracle-normalized efficiency');ax.tick_params(axis='x',labelsize=9)
def a4(ax):
 d=df('v28_source_target_rank_grid.csv');rankplot(ax,d[d.target_rank==4],'source_rank','score_energy_recovery','direction',['RNAi to CRISPR' if d.direction.iloc[0].startswith('Achilles') else 'CRISPR to RNAi','CRISPR to RNAi' if d.direction.iloc[0].startswith('Achilles') else 'RNAi to CRISPR']);ax.set(xlabel='Leading source PCs',ylabel='Recovery of first four target PCs')
def g4(ax):
 rankplot(ax,df('v31_SECONDARY_forward_compression_grid.csv'),'source_rank','score_energy_recovery','target_rank',['Target rank 4','Target rank 8']);ax.set(xlabel='Leading source PCs',ylabel='Drug-response score recovery')
def globalbar(ax):
 vals=[V['v31_forward_R2'],V['global_only_R2'],V['target_demeaned']['directions']['forward']['R2'],V['both_demeaned']['directions']['forward']['R2']];ax.bar(range(4),vals,color=colors[0]);ax.set_xticks(range(4),['Full map','Global-only','Target\ndemeaned','Both\ndemeaned']);ax.set_ylabel('Held-out R² (different targets after demeaning)')
def lineage(ax,f,col,fw,rv):
 t=df(f).pivot(index='lineage',columns='direction',values=col); d=(t[fw]-t[rv]).sort_values();ax.scatter(d,np.arange(len(d)),color=colors[0]);ax.set_yticks(range(len(d)),d.index,fontsize=8);ax.axvline(0,color='gray',lw=.8);ax.set_xlabel('Forward minus reciprocal score recovery')
def null(ax,file,col,obs):
 t=df(file)[col];ax.hist(t,bins=32,color='#a9bdc7',edgecolor='white');ax.axvline(obs,color=colors[1],lw=2);ax.set(xlabel='Held-out R² under shuffled training pairs',ylabel='Permutation count');ax.text(.97,.95,f'Observed R² = {obs:.5f}\nP = {(1+(t>=obs).sum())/(len(t)+1):.3f}',transform=ax.transAxes,ha='right',va='top')
if (S/'v21_same_models_matched_gene_states.csv').is_file():
 make('Figure_1',[scatter,rank1])
else:
 print('Figure 1 omitted: regenerate local paired scores with historical v21; see README.')
make('Figure_2',[lambda ax:bars(ax,A,'transport_efficiency',['CRISPR to RNAi','RNAi to CRISPR']),a4]);make('Figure_3',[lambda ax:bars(ax,G,'efficiency',['Genetic to drug','Drug to genetic']),g4]);make('Figure_4',[globalbar,lambda ax:lineage(ax,'v32_both_demeaned_lineage.csv','score_energy','forward','reverse')])
# Archived original Figure 5 script, output to cca/deliverables.
subprocess.run([sys.executable,str(R/'cca/make_figure.py')],check=True)
import shutil
for ext in ['png','pdf']:shutil.copy2(R/'cca/deliverables'/f'Figure_5_CCA_validation.{ext}',O/f'Figure_5.{ext}')
def box(ax):
 d=df('v21_matched_gene_split_half.csv');ax.boxplot([d[c] for c in d.columns],tick_labels=['CRISPR\ninternal','RNAi\ninternal','Cross-assay\nA','Cross-assay\nB'],showfliers=False);ax.set_ylabel('Split-half correlation');ax.axhline(0,color='gray',lw=.8)
def rankS(ax):
 rankplot(ax,df('v23_transport_rank_curve.csv'),'rank','entrywise_R2','direction',['CRISPR to RNAi','RNAi to CRISPR']);ax.set(xlabel='Leading PC rank',ylabel='Held-out R²')
make('Supplementary_Figure_1',[box,rankS]);make('Supplementary_Figure_2',[lambda ax:null(ax,'v27_0_1_forward_pairing_null.csv','forward_null_R2',A['forward']['transport_R2']),lambda ax:lineage(ax,'v27_0_1_primary_lineage_results.csv','score_energy_recovery','DepMap_to_AchillesRNAi','AchillesRNAi_to_DepMap')],True)
d=df('v28_source_target_rank_grid.csv'); v=max(abs(d.score_energy_recovery.min()),abs(d.score_energy_recovery.max())); norm=TwoSlopeNorm(vmin=-v,vcenter=0,vmax=v)
def heat(ax,direction):
 t=d[d.direction==direction].pivot(index='target_rank',columns='source_rank',values='score_energy_recovery').reindex(index=ranks,columns=ranks); im=ax.imshow(t,origin='lower',norm=norm,cmap='RdBu',aspect='auto');ax.set_xticks(range(6),ranks);ax.set_yticks(range(6),ranks);ax.set(xlabel='Leading source PCs',ylabel='Leading target PCs');ax.figure.colorbar(im,ax=ax,label='Score-energy recovery')
make('Supplementary_Figure_3',[lambda ax:heat(ax,'DepMap_to_AchillesRNAi'),lambda ax:heat(ax,'AchillesRNAi_to_DepMap')]);make('Supplementary_Figure_4',[lambda ax:null(ax,'v31_FORWARD_pairing_null.csv','null_R2',G['forward']['transport_R2']),lambda ax:lineage(ax,'v31_PRIMARY_lineage_results.csv','score_energy_recovery','SangerCRISPR_to_GDSC2','GDSC2_to_SangerCRISPR')],True)
p=df('v31_SECONDARY_forward_per_PC.csv').sort_values('pc')
def pc(ax):ax.scatter(p.pc,p.score_R2,color=colors[0]);ax.axhline(0,color='gray',lw=.8);ax.set(xlabel='Target PC',ylabel='Held-out PC score R²')
def conc(ax):ax.plot(p.pc,p.positive_transport_weight.cumsum()/p.positive_transport_weight.sum(),'-o',ms=3,color=colors[0]);ax.set(xlabel='Target PCs included',ylabel='Cumulative positive transported variance',ylim=(0,1.05))
make('Supplementary_Figure_5',[pc,conc]);make('Supplementary_Figure_6',[lambda ax:null(ax,'v32_target_demeaned_pairing_null.csv','null_R2',V['target_demeaned']['directions']['forward']['R2']),lambda ax:null(ax,'v32_both_demeaned_pairing_null.csv','null_R2',V['both_demeaned']['directions']['forward']['R2'])]);print('Generated figure sets in',O,'(11 with local paired scores; otherwise 10)')

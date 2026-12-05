"""Reproducible submission figure: QC, cell scores and specimen-matched direction."""
from pathlib import Path
import argparse
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
p=argparse.ArgumentParser();p.add_argument('results',type=Path);a=p.parse_args();r=a.results
qc=pd.read_csv(r/'qc.csv'); d=pd.read_csv(r/'summary_min20.csv'); z=pd.read_csv(r/'paired_specimen_effects.csv'); z=z[z.MinCells==20]
genes='DES CNN1 OGN LGALS7B LGALS7 KRT5 KRT6A PKP1 S100A8 S100A9'.split()
types=['Epithelial','Contractile','Fibroblast','Endothelial','Myeloid','Neutrophil','T_NK','B_plasma','Mast','Unassigned']
fig=plt.figure(figsize=(11,8.3),layout='constrained');gs=fig.add_gridspec(2,1,height_ratios=[1.2,1]); top=gs[0].subgridspec(1,2,width_ratios=[1,2.4]);ax=fig.add_subplot(top[0]);ax.bar(qc.Sample,qc.QCPass,color='#287c85',label='Retained');ax.bar(qc.Sample,qc.InputCells-qc.QCPass,bottom=qc.QCPass,color='#aebbc2',label='Excluded');ax.set(ylabel='Cell barcodes',title='A  Quality control');ax.legend(frameon=False,fontsize=8)
ax=fig.add_subplot(top[1]);d=d[d.CellType.isin(types)];sc=ax.scatter(d.Gene.map({g:i for i,g in enumerate(genes)}),d.CellType.map({c:i for i,c in enumerate(types)}),s=2.4*d.PercentExpressing,c=np.log1p(d.MeanCP10K),cmap='viridis',edgecolors='none');ax.set_xticks(range(len(genes)),genes,rotation=55,ha='right');ax.set_yticks(range(len(types)),[x.replace('_','/') for x in types]);ax.invert_yaxis();ax.set_title('B  Cell-score expression (specimen means)');fig.colorbar(sc,ax=ax,label='log(1 + mean CP10K)',shrink=.7);ax.legend(handles=[plt.scatter([],[],s=2.4*v,c='gray',label=f'{v}%') for v in [10,50,90]],loc='upper center',bbox_to_anchor=(.5,-.30),ncol=3,frameon=False,fontsize=8,title='Detected cells')
bot=gs[1].subgridspec(1,5); colors=dict(zip(['T1','T2','T3','T4'],['#0072b2','#d55e00','#009e73','#cc79a7']))
for i,g in enumerate(['DES','CNN1','OGN','LGALS7','LGALS7B']):
 ax=fig.add_subplot(bot[i]);
 for j,m in enumerate(['cell_score','cluster_k25']):
  w=z[(z.Gene==g)&(z.Method==m)]
  for _,q in w.iterrows():
   ax.plot([j-.17,j+.17],[np.log1p(q.ReferenceMean),np.log1p(q.TargetMean)],marker='o',ms=3,color=colors[q.Sample],alpha=.85)
 ax.set_xticks([0,1],['Score','Cluster'],rotation=25);ax.set_title(('C  ' if i==0 else '')+g);ax.set_ylabel('log(1 + mean CP10K)' if i==0 else '');ax.grid(axis='y',alpha=.2)
 if i==4: ax.legend(handles=[Line2D([0],[0],color=c,marker='o',label=k) for k,c in colors.items()],frameon=False,fontsize=8,loc='upper left')
fig.savefig(r/'Figure_5.pdf');fig.savefig(r/'Figure_5.png',dpi=300);fig.savefig(r/'Figure_5.tiff',dpi=600, pil_kwargs={'compression':'tiff_lzw'})

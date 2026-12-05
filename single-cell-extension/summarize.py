"""Compare cell-scoring and clustering approaches, keeping specimens as units."""
from pathlib import Path
import argparse
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('results',type=Path);a=p.parse_args();r=a.results
d=pd.read_csv(r/'sample_expression.csv'); d['Method']='cell_score'
c=pd.read_csv(r/'cluster_expression.csv');c['Method']='cluster_k'+c.K.astype(str);c=c.drop(columns='K')
allx=pd.concat([d,c],ignore_index=True)
pairs={'DES':'Contractile','CNN1':'Contractile','OGN':'Fibroblast','LGALS7':'Epithelial','LGALS7B':'Epithelial'}
out=[]
for method,x in allx.groupby('Method'):
 for n in (10,20,30):
  for gene,typ in pairs.items():
   ref='Fibroblast' if typ=='Epithelial' else 'Epithelial'
   sub=x[(x.Gene==gene)&(x.CellCount>=n)]
   a1=sub[sub.CellType==typ].set_index('Sample'); a2=sub[sub.CellType==ref].set_index('Sample')
   for s in sorted(set(a1.index)&set(a2.index)):
    v=a1.loc[s,'MeanCP10K'];w=a2.loc[s,'MeanCP10K']
    out.append((method,n,gene,typ,ref,s,v,w,v-w,a1.loc[s,'CellCount'],a2.loc[s,'CellCount']))
z=pd.DataFrame(out,columns=['Method','MinCells','Gene','Target','Reference','Sample','TargetMean','ReferenceMean','Difference','TargetCells','ReferenceCells'])
z.to_csv(r/'paired_specimen_effects.csv',index=False)
summary=z.groupby(['Method','MinCells','Gene']).Difference.agg(N='size',MedianDifference='median',Positive=lambda v:(v>0).sum(),Negative=lambda v:(v<0).sum(),Ties=lambda v:(v==0).sum()).reset_index()
summary.to_csv(r/'paired_sensitivity_summary.csv',index=False)
fig,axs=plt.subplots(1,5,figsize=(14,4.2))
for ax,(g,typ) in zip(axs,pairs.items()):
 for j,m in enumerate(['cell_score','cluster_k25']):
  w=z[(z.Gene==g)&(z.Method==m)&(z.MinCells==20)]
  for _,q in w.iterrows():
   ax.plot([j-.15,j+.15],[np.log1p(q.ReferenceMean),np.log1p(q.TargetMean)],marker='o',alpha=.7,label=q.Sample)
 ax.set_xticks([0,1],['Cell score','Cluster'],rotation=35);ax.set_title(g);ax.set_ylabel('log1p mean CP10K' if g=='DES' else '')
 ax.grid(axis='y',alpha=.2)
fig.suptitle('Specimen-matched expression: reference (left) to target (right) within each method')
fig.tight_layout();fig.savefig(r/'paired_expression.pdf');fig.savefig(r/'paired_expression.png',dpi=300);plt.close(fig)

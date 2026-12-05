"""Independent per-specimen unsupervised clustering, target genes excluded.
Cluster labels are inferred from fixed lineage markers, not published annotations.
"""
import argparse,gzip,pathlib
import numpy as np,pandas as pd
from scipy.io import mmread
from sklearn.decomposition import TruncatedSVD
from sklearn.cluster import KMeans
from sklearn.preprocessing import normalize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('data',type=pathlib.Path);p.add_argument('out',type=pathlib.Path);a=p.parse_args()
genes='DES CNN1 OGN LGALS7B LGALS7 KRT5 KRT6A PKP1 S100A8 S100A9'.split()
markers={'Epithelial':'EPCAM KRT8 KRT18 KRT19 KRT14','Fibroblast':'COL1A1 COL1A2 DCN LUM PDGFRA','Contractile':'ACTA2 TAGLN MYH11 RGS5 CSPG4','Endothelial':'PECAM1 VWF KDR CLDN5','Myeloid':'LST1 TYROBP CD68 FCER1G','Neutrophil':'FCGR3B CSF3R CXCR2 FPR1','T_NK':'CD3D CD3E NKG7 TRAC','B_plasma':'MS4A1 CD79A MZB1 JCHAIN','Mast':'TPSAB1 TPSB2 KIT'}
rows=[]; qc=[]; clusters=[]; cells=[]
fig,axs=plt.subplots(2,2,figsize=(11,9))
palette=dict(zip(list(markers)+['Unassigned'],plt.get_cmap('tab10').colors))
for s,ax in zip(['T1','T2','T3','T4'],axs.flat):
 f=pd.read_csv(a.data/(s+'features.tsv.gz'),sep='\t',header=None); b=pd.read_csv(a.data/(s+'barcodes.tsv.gz'),header=None)[0]
 with gzip.open(a.data/(s+'matrix.mtx.gz'),'rb') as h:x=mmread(h).tocsc()
 names=f[1].astype(str).to_numpy(); total=np.asarray(x.sum(0)).ravel(); nf=np.diff(x.indptr); mt=np.asarray(x[np.char.startswith(names.astype(str),'MT-'),:].sum(0)).ravel()
 keep=(total>=200)&(nf>=200)&(mt/np.maximum(total,1)<=.1)
 x=x[:,keep]; total=total[keep]; b=b[keep].to_numpy(); norm=normalize(x.T,norm='l1',axis=1).tocsr()*10000
 log=norm.copy();log.data=np.log1p(log.data)
 mean=np.asarray(log.mean(0)).ravel(); var=np.asarray(log.power(2).mean(0)).ravel()-mean**2
 allowed=~np.isin(names,genes)&~np.char.startswith(names.astype(str),'MT-')
 hv=np.argsort(np.where(allowed,var,-np.inf))[-2000:]
 emb=TruncatedSVD(n_components=30,random_state=42).fit_transform(log[:,hv])
 def get(g,m):
  i=np.flatnonzero(names==g)
  return m[:,i[0]].toarray().ravel() if len(i)==1 else np.full(m.shape[0],np.nan)
 scores=np.stack([np.nanmean(np.stack([get(g,log) for g in v.split()]),axis=0) for v in markers.values()],axis=1)
 for k in (15,25,35):
  cl=KMeans(n_clusters=k,n_init=10,random_state=42).fit_predict(emb); label=np.full(len(b),'Unassigned',object)
  for c in range(k):
   mask=cl==c; means=np.mean(scores[mask],axis=0); order=np.argsort(means); best=order[-1]; second=order[-2]
   lab=list(markers)[best] if means[best]>=.25 and means[best]-means[second]>=.15 else 'Unassigned'
   label[mask]=lab; clusters.append([s,k,c,mask.sum(),lab,*means])
  for g in genes:
   y=get(g,norm)
   for typ in sorted(set(label)):
    z=y[label==typ]; rows.append([s,k,typ,g,len(z),np.mean(z),100*np.mean(z>0)])
  if k==25:
   cells.append(pd.DataFrame({'Sample':s,'Barcode':b,'Cluster':cl,'CellType':label,'SVD1':emb[:,0],'SVD2':emb[:,1]}))
   for typ in sorted(set(label)):
    m=label==typ;ax.scatter(emb[m,0],emb[m,1],s=2,alpha=.5,c=[palette[typ]],label=typ)
   ax.set(title=s,xlabel='SVD1',ylabel='SVD2')
handles=[plt.Line2D([0],[0],marker='o',linestyle='',color=v,label=k) for k,v in palette.items()]
fig.legend(handles=handles,loc='lower center',ncol=5);fig.tight_layout(rect=[0,.09,1,1]);fig.savefig(a.out/'cluster_embedding.pdf');plt.close(fig)
pd.DataFrame(rows,columns=['Sample','K','CellType','Gene','CellCount','MeanCP10K','PercentExpressing']).to_csv(a.out/'cluster_expression.csv',index=False)
pd.DataFrame(clusters,columns=['Sample','K','Cluster','CellCount','CellType',*markers]).to_csv(a.out/'cluster_marker_scores.csv',index=False)
pd.concat(cells).to_csv(a.out/'cluster_labels.csv.gz',index=False)

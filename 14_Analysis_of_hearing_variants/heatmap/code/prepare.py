# Hearing-associated variants | Prepare matched variant-peak and expression matrices for the paired heatmap.
import glob
import os
import xml.etree.ElementTree as ET
import zipfile
import numpy as np
import pandas as pd
import pandas as pd, numpy as np, zipfile, xml.etree.ElementTree as ET, glob, subprocess, os
from pathlib import Path
Path('data').mkdir(exist_ok=True)
from links import load_links
colors=dict(zip(['RMC1','RMC2','RPC','Mitotic RPC','MPC','MC','SDC','Mitotic FPC','FPC','ISC/IDC','KOC','MSDC','RC','OSC/HeC','HC'],['#ff9896','#c49c94','#99df8a','#28a3ff','#15becf','#afc7e8','#c4b0d5','#1f76b3','#ff7f0f','#d72929','#ab40fc','#e377c3','#b6bd61','#ffbb78','#289e67']))
T={t: colors[t] for t in ['HC','ISC/IDC','OSC/HeC','KOC','MC','MPC','MSDC','SDC','FPC','Mitotic FPC','RPC','Mitotic RPC','RC','RMC1','RMC2']}
C=dict(zip(['Splice','Frameshift/Start/Stop','Missense','Synonymous','Noncoding','Other'],['#006b76','#db7a39','#bc4575','#5b91ce','#8b9b39','#8392a5']))
mean=pd.read_csv(os.environ['GWAS_RNA_MEAN'],sep='\t',index_col=0)[list(T)]
# Transform subtype averages before standardizing each gene across subtypes.
y=np.log1p(mean)
Z=y.sub(y.mean(axis=1),axis=0).div(y.std(axis=1),axis=0)
pd.DataFrame(list(T.items()),columns=['Subtype','Color']).to_csv('data/cell_colors.tsv',sep='\t',index=False)
scores={}
with zipfile.ZipFile(glob.glob('../../data/Epithelial*genes.xlsx')[0]) as z:
 strings=[''.join(i.itertext()) for i in ET.fromstring(z.read('xl/sharedStrings.xml'))]
 for _,row in ET.iterparse(z.open('xl/worksheets/sheet1.xml')):
  if not row.tag.endswith('}row') or row.get('r')=='1':continue
  d={c.get('r')[0]:strings[int(c[0].text)] if c.get('t')=='s' else c[0].text for c in row if len(c)}
  key=(d['I'],d['E'])
  val=float(d['D'])
  assert scores.setdefault(key,val)==val,key
  row.clear()
print('Scores',len(scores),list(scores.items())[:2])
data=load_links()
summary=[]
for name,d in data.items():
 for layout in ['2']:
  rows=[]
  for (v,p),z in d.groupby(['variant','peak'],sort=False):
   genes=list(z.target.unique())
   ts=[t for t in T if t in set(z.subtype)]
   assert all((p,t) in scores for t in ts),(p,ts)
   opened=set(' | '.join(z.Open).split(' | '))
   for gs in ([[g] for g in genes] if layout=='1' else [genes]):
    rows.append([v,p,' | '.join(gs),' | '.join(ts),z.GDC6.iloc[0],' | '.join(t for t in T if t in opened)])
  m=pd.DataFrame(rows,columns=['variant','peak','genes','subtype','GDC6','Open'])
  m.index=np.arange(1,len(m)+1);m.index.name='column'
  A=np.array([[scores.get((p,t),np.nan) for p in m.peak] for t in T])
  O=np.array([[t in s.split(' | ') for s in m.Open] for t in T])
  R=np.stack([Z.loc[g.split(' | ')].mean(axis=0).values for g in m.genes],axis=1)
  assert np.isfinite(R).all() and A.shape==R.shape==O.shape
  ref=set(zip(d.variant,d.peak,d.target))
  assert {(r.variant,r.peak,g) for r in m.itertuples() for g in r.genes.split(' | ')}==ref
  assert len(m)==(len(ref) if layout=='1' else len(set(zip(d.variant,d.peak))))
  assert np.isfinite(A).any(axis=0).all()
  prefix='data/'+name+'_'+layout+'_'
  m.to_csv(prefix+'index.csv',encoding='utf-8-sig')
  for field,x in [('mlog10p',A),('open',O),('rna',R)]:
   pd.DataFrame(x,index=list(T),columns=m.index).to_csv(prefix+field+'.csv',na_rep='NA')
  summary.append([name,len(m),m.variant.nunique(),m.peak.nunique(),d.target.nunique()])
  print(summary[-1])
pd.DataFrame(summary,columns=['group','columns','variants','peaks','genes']).to_csv('data/summary.csv',index=False)

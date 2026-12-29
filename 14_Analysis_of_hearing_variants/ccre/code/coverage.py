# Hearing-associated variants | Prepare the GJB2 and GJB6 locus tracks and matching P2G links.
import os
from pathlib import Path
from glob import glob
import numpy as np, pandas as pd, gzip, re
from scipy.ndimage import gaussian_filter1d
import scipy
target='chr13:20222500-20222999'
def save(x,name):
 x.to_csv('data/'+name+'.csv',index=False)
columns=['variant_key','target_gene','raw_region','subtype','p2g_correlation','p2g_fdr','start1','end1','start2','end2','difference_open','atac_match']
a=pd.read_csv(str(Path(os.environ['GWAS_RESULTS_ROOT']) / 'results/disease_supported/csv/p2g.csv'),usecols=columns,low_memory=False)
v=pd.read_csv('data/variants.csv')
# Restrict links to the focal MSDC peak and the alleles in the locus panel.
p=a[(a.raw_region==target)&(a.subtype=='MSDC')&a.variant_key.isin(v.variant_key)&a.target_gene.isin(['GJB2','GJB6'])].drop_duplicates()
print(p.iloc[:2].to_string(index=False),len(p))
assert len(p)==26 and set(p.variant_key)==set(v.variant_key)
save(p,'P2G')
gene_rows=[]
with gzip.open(str(Path(os.environ['GWAS_RESULTS_ROOT']) / 'gencode.gtf.gz'),'rt') as f:
 for line in f:
  if not line.startswith('chr13\t'): continue
  chrom,src,feature,st,en,_,strand,_,ann=line.split('\t')
  st,en=int(st),int(en)
  if en<20100000 or st>20400000 or feature not in ('gene','transcript','exon','CDS'): continue
  def get(k):
   m=re.search(k+' "([^"]+)"',ann)
   return m.group(1) if m else ''
  if get('gene_name') not in ['GJB2','GJB6']: continue
  gene_rows.append([get('gene_name'),feature,st,en,strand,get('transcript_id'),'MANE_Select' in ann,'Ensembl_canonical' in ann])
g=pd.DataFrame(gene_rows,columns=['gene','feature','start','end','strand','transcript','mane','canonical'])
print(g[g.feature.isin(['gene','transcript'])].head(20))
tx=g[g.feature=='transcript'].sort_values(['mane','canonical'],ascending=False).drop_duplicates('gene')
assert len(tx)==2
gg=g[g.transcript.isin(tx.transcript)]
print(gg.to_string(index=False))
save(gg,'gene_models')
tss=np.where(tx.strand=='+',tx.start,tx.end)
print('TSS',list(zip(tx.gene,tss)))
L=(min(tx.start.min(),20222500)-10000)//5000*5000
U=(max(tx.end.max(),20222999)+14999)//5000*5000
assert 20000001<=L<U<=20500000
print('window',L,U)
cells=pd.read_csv('tmp/cells.tsv',sep='\t')
def load(s):
 x=pd.read_csv('tmp/'+s+'.local.tsv',sep='\t',names=['bed0','end','barcode'])
 x['key']=s+'#'+x.barcode
 x['start']=x.bed0+1
 return x[['key','start','end']]
all_depth=pd.concat([pd.read_csv('tmp/'+s+'.depth.tsv',sep='\t') for s in cells['sample'].unique()])
cells=cells.merge(all_depth,on='key',how='left',validate='one_to_one')
cells['matched']=cells.depth.notna()
d=pd.concat([load(s) for s in cells['sample'].unique()]).merge(cells[['key','sample','type']],on='key',validate='many_to_one')
d=d.drop_duplicates(['key','start','end'])
proxy=d[(d.start<=20223125)&(d.end>=20222130)]
cells['proxy_hit']=cells.key.isin(proxy.key)
cells['proxy_orig']=cells.proxy>0
print('proxy overlap QC',pd.crosstab(cells.proxy_orig,cells.proxy_hit))
print('matches',len(cells),cells.matched.sum())
summary=cells.groupby(['sample','type']).agg(annotated_cells=('key','size'),matched_cells=('matched','sum'),nuclear_fragments=('depth','sum'),proxy_cells=('proxy_hit','sum'),proxy_matrix_cells=('proxy_orig','sum')).reset_index()
save(summary,'library_by_subtype')
assert cells.matched.mean()>.90 and len(d)>0
T=dict(pd.read_csv('../heatmap/data/cell_colors.tsv',sep='\t').values)
T={'MSDC':T.pop('MSDC'),**T}
intervals={'overview':(L,U,65,10),'local':(20222000,20223500,8,1)}
records=[]
for view,(left,right,sigma,step) in intervals.items():
 x=np.arange(left,right+1)
 cols={'chr13_position':x[::step]}
 for t in T:
  z=d[(d.type==t)&(d.start<=right)&(d.end>=left)]
  sub=cells[(cells.type==t)&cells.matched]
  total=sub.depth.sum()
  delta=np.zeros(len(x)+1)
  np.add.at(delta,np.maximum(z.start.values,left)-left,1)
  np.add.at(delta,np.minimum(z.end.values,right)-left+1,-1)
  counts=np.cumsum(delta[:-1])
  scaled=counts*1e6/total
  y=gaussian_filter1d(scaled,sigma=sigma)
  cols[t]=y[::step]
  if view=='local':
   cut=(x>=20222500)&(x<=20222999)
   hit=z[(z.start<=20222999)&(z.end>=20222500)]
   ix=np.argmax(y[cut])
   records.append([t,T[t],len(sub),int(total),len(hit),hit.key.nunique(),hit['sample'].nunique(),100*hit.key.nunique()/len(sub),int(counts[cut].max()),int(x[cut][ix]),y[cut][ix],y[cut].mean(),y.max()])
   cols[t+'_raw']=counts.astype(int)
 save(pd.DataFrame(cols),view)
q=pd.DataFrame(records,columns=['subtype','color','cells','nuclear_fragments','fragments_overlapping','positive_cells','libraries_positive','positive_pct','max_raw_depth','summit_hg38','max_smoothed_CPM','mean_smoothed_CPM','window_max_CPM'])
save(q,'track_summary')
print(q.round(4).to_string(index=False))
print('coverage ready')

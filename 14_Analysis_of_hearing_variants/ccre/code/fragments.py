# Hearing-associated variants | Extract subtype-specific fragment signals for the representative locus.
import os
"""Read fragments once per library. Retain observed fragment spans in the locus and whole-genome nuclear library sizes."""
import numpy as np, pandas as pd, sys, gzip, h5py, re
from pathlib import Path
from multiprocessing import Pool
from collections import Counter
sys.path.insert(0,os.environ['GWAS_CODE_ROOT'])
from prepare_inputs import strings
base=Path(os.environ["GWAS_FRAGMENTS"])
with h5py.File('../../data/reh_scenicplus_output/GEX_ACC_mudata.h5mu') as h:
 m=h['mod/scATAC']; obs=m['obs']
 cells=pd.DataFrame({'key':strings(obs['_index']),'type':strings(obs['subtype']),'library':strings(obs['orig.ident'])})
 cells[['sample','barcode']]=cells.key.str.split('#',expand=True)
 assert (cells.library.str.replace('pcw_','pcw')==cells['sample']).all()
 assert cells.key.is_unique
 regions=strings(m['var/_index'])
 ix=[i for i,s in enumerate(regions) if re.match('chr13:2022212[89]-20223125$',s)]
 print('proxy',ix,regions[ix])
 if ix: cells['proxy']=m['X'][:,ix[0]]
cells.to_csv('tmp/cells.tsv',sep='\t',index=False)
canonical={b'chr'+str(i).encode() for i in list(range(1,23))+['X','Y']}
def sample(s):
 src=base/(s+'_fragments.tsv.gz')
 dest=Path('tmp/'+s+'.depth.tsv')
 if dest.exists():return
 ids=set(cells.loc[cells['sample']==s,'barcode'].str.encode('ascii'))
 n=Counter(); chrom=Counter(); local=0
 with gzip.open(src,'rb') as fh,open('tmp/'+s+'.local.tsv','wb') as out:
  for line in fh:
   if line.startswith(b'#'):continue
   c,a,b,k,_=line.split(b'\t',4)
   if c not in canonical:continue
   if k in ids:
    n[k]+=1
    if c==b'chr13' and int(a)<20500000 and int(b)>20000000:
     out.write(a+b'\t'+b+b'\t'+k+b'\n');local+=1
   if c==b'chr1':chrom[c]=max(chrom[c],int(b))
 print(s,len(n),len(ids),sum(n.values()),local,chrom,flush=True)
 pd.DataFrame({'key':[s+'#'+k.decode() for k in n],'depth':list(n.values())}).to_csv(str(dest)+'.tmp',index=False,sep='\t')
 Path(str(dest)+'.tmp').replace(dest)
if __name__=='__main__':
 samples=sorted(cells['sample'].unique(),key=lambda s:-(base/(s+'_fragments.tsv.gz')).stat().st_size)
 with Pool(7) as pool:pool.map(sample,samples,chunksize=1)
 print('Fragments complete')

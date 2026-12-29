# Hearing-associated variants | Prepare the subtype TF and peak network tables.
import os
from pathlib import Path
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import json, sys
import numpy as np
import pandas as pd
import h5py, scipy
from scipy.sparse import csc_matrix

base = Path('../data_select')
out = Path('tables')
keys = ['group','subtype','variant_key']
def read(path):
    return pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False)
def save(df,name):
    if "group" in df.columns:
        df = df.assign(group=df["group"].map(group_labels.__getitem__))
    df.to_csv(out / name,index=False,encoding='utf-8-sig')
def strings(node):
    if isinstance(node,h5py.Dataset):
        return node.asstr()[...]
    codes = node['codes'][...]
    labels = strings(node['categories'])
    result = np.full(len(codes),'',dtype=object)
    result[codes>=0]=labels[codes[codes>=0]]
    return result

print(sys.version, pd.__version__, np.__version__, h5py.__version__, scipy.__version__)
groups,types,observations,_,raw,_=json.loads((base/'data.json').read_text())
# Group order follows the two source worksheets.
assert len(groups) == len(set(groups)) == 2 and len(set(types)) == 15
# These group names describe gene lists and do not assert variant pathogenicity.
group_labels = dict(zip(groups, ["Syndromic", "Nonsyndromic"]))
src={}
with ZipFile('../data/loss_gene_P2G_GDC6_motifbreakR.xlsx') as book:
    for i,g in enumerate(groups,1):
        sheet=ET.fromstring(book.read(f'xl/worksheets/sheet{i}.xml'))
        for row in sheet.findall('.//{*}row')[1:]:
            cells={c.get('r').rstrip('0123456789'):''.join(c.itertext()) for c in row}
            src[g,cells['B']]=cells
assert len(src)==1085
p=read('../batplot/P2G_links.csv').rename(columns={'variant':'variant_key','Subtype':'subtype'}).drop_duplicates()
assert set(zip(p.group,p.variant_key))==set(src)
assert set(p[keys+['peak','gene']].itertuples(index=False,name=None))=={(groups[r[1]],r[2],r[3],r[9],r[10]) for r in raw}
a=read(base/'variant_motif_details.csv')
a=a[(a.pct_in>30)&(a.log2FC>=.25)].copy()
assert (a.effect=='strong').all()
a['version']='strong_expressed_TFs'
audit=read(base/'TF_gt30_representative_audit.csv')
b=audit[pd.to_numeric(audit.pct,errors='coerce')>30].rename(columns={'motif_TF':'TF'})
b=b.merge(read(base/'dashboard_expression.csv'),how='left',on=['TF','subtype'],validate='many_to_one')
assert np.allclose(b.pct.astype(float),b.pct_in)
b=b[b.log2FC>=.25].merge(read(Path(os.environ['GWAS_RESULTS_ROOT']) / 'results/p2g_motif/summary.csv').rename(columns={'motif_TF':'TF'}),how='left',on=['variant_key','TF'],validate='many_to_one')
assert b.motif_ID.notna().all()
b['version']='motif_TF'
b['site_row']=''
cols=['version']+keys+['TF','n_cells','n_positive','pct_in','log2FC','effect','delta_pct','effect_direction','motif_ID','source','variant_interval_strand','site_row']
e=pd.concat([a[cols],b[cols]],ignore_index=True)
for row in e.itertuples():
    cell=src[row.group,row.variant_key]
    assert row.subtype in cell['W'].split(' | ')
    assert row.TF in cell['AZ'].split(' | ') if row.version=='strong_expressed_TFs' else row.TF==cell['BA']
expected={(['strong_expressed_TFs','motif_TF'][r[0]],groups[r[1]],r[2],r[3],r[4],r[8]) for r in observations if (r[5] or 0)>30 and r[6]>=.25}
assert set(e[['version']+keys+['TF','motif_ID']].itertuples(index=False,name=None))==expected
links=e.merge(p,how='left',on=keys)
assert links[['peak','gene']].notna().all().all()
assert (links.peak!='').all() and (links.gene!='').all()
for q in links.itertuples():
    chrom,pos,_,_=q.variant_key.split(':')
    pc,coord=q.peak.split(':')
    low,high=map(int,coord.split('-'))
    assert chrom==pc and low<=int(pos)<=high, q
for (g,v),z in links.groupby(['group','version']):
    print(g,v,z[['variant_key','TF','peak','gene']].nunique().to_dict(),z.drop_duplicates(['variant_key','subtype']).effect.value_counts().to_dict())
print(links.groupby(['version','group','subtype'])[['TF','peak','gene','variant_key']].nunique().to_string())
save(links,'motif_evidence.csv')
print('Source and threshold checks passed',flush=True)

names=sorted(set(links.gene)|set(links.TF))
with h5py.File('../../data/reh_scenicplus_output/GEX_ACC_mudata.h5mu') as h:
    m=h['mod/scRNA']
    features=np.array([s.upper() for s in strings(m['var/_index'])])
    sub=strings(m['obs/subtype'])
    samples=strings(m['obs/orig.ident'])
    x=m['X']
    assert x.attrs['encoding-type']=='csc_matrix'
    mat=csc_matrix((x['data'][:],x['indices'][:],x['indptr'][:]),shape=x.attrs['shape'])
    mat.sum_duplicates()
    mat.eliminate_zeros()
    assert mat.data.min()>=0 and np.all(mat.data==np.floor(mat.data))
lib=np.asarray(mat.sum(axis=1,dtype=float)).ravel()
valid=(lib>0)&(sub!='')&(samples!='')
assert set(sub[valid])==set(types)
print('cells',len(sub),valid.sum())
hits={n:np.flatnonzero(features==n.upper()) for n in names}
matched=[n for n in names if len(hits[n])==1]
print('missing or ambiguous',[(n,len(hits[n])) for n in names if n not in matched])
values=mat[:,[hits[n][0] for n in matched]].toarray().astype(float)[valid]*10000/lib[valid,None]
del mat
expr=[]
for t in types:
    mask=sub[valid]==t
    ins=values[mask]
    u=ins.mean(axis=0)
    fc=np.log2((1+u)/(1+values[~mask].mean(axis=0)))
    pos=(ins>0).sum(axis=0)
    for j,n in enumerate(matched):
        expr.append([t,n,len(ins),pos[j],100*pos[j]/len(ins),fc[j],u[j],np.log2(1+u[j])])
expr=pd.DataFrame(expr,columns=['subtype','symbol','n_cells','n_positive','pct_in','log2FC','mean_CP10K','log2_1p_mean_CP10K'])
save(expr,'expression.csv')
tf=e.merge(expr,left_on=['subtype','TF'],right_on=['subtype','symbol'],how='left',validate='many_to_one')
for field in ['n_cells','n_positive','pct_in','log2FC']:
    assert np.allclose(tf[field+'_x'],tf[field+'_y'],atol=1e-8,rtol=1e-8)
z=links.drop_duplicates(['version']+keys+['TF','peak','gene'])
z=z[['version']+keys+['TF','pct_in','log2FC','peak','gene']].merge(expr[['subtype','symbol','mean_CP10K','log2_1p_mean_CP10K']].rename(columns={'symbol':'gene'}),on=['subtype','gene'],how='left',validate='many_to_one')
save(z,'variant_paths.csv')
print('RNA and exact paths verified',len(z),flush=True)

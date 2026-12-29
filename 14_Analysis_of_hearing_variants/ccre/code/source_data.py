# Hearing-associated variants | Align locus variants, motif comparisons and network evidence for plotting.
import os
"""Cross-check cell IDs and library depths, export plot source records."""
import h5py, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
c=pd.read_csv('tmp/cells.tsv',sep='\t')
with h5py.File('../../data/reh_scenicplus_output/GEX_ACC_mudata.h5mu') as f:
 obs=f['mod/scATAC/obs']
 c['cisTopic_nr_frag']=obs['cisTopic_nr_frag'][:]
 c['cisTopic_nr_acc']=obs['cisTopic_nr_acc'][:]
 print(c.cisTopic_nr_frag.describe())
bp=pd.read_csv('data/motif_comparison.csv')
v=pd.read_csv('data/variants.csv')
v['figure_id']=np.arange(1,len(v)+1)
v['allele_type']=np.select([v.ref.str.len()>v.alt.str.len(),v.ref.str.len()<v.alt.str.len()],['deletion','insertion'],default='SNV')
v['GJB6_MANE_region']=np.where(v.pos<20222695,'3_prime_UTR','CDS')
v['MSDC_Motif_TF']=v.variant_key.map(dict(zip(bp.variant,bp.TF)))
v['is_focus']=v.MSDC_Motif_TF.notna()
v.to_csv('data/variant_map.csv',index=False)
grn=pd.read_csv('../grn_plot/tables/motif_evidence.csv')
grn=grn[(grn['subtype']=='MSDC')&(grn['gene'].isin(['GJB2','GJB6']))&(grn['peak']=='chr13:20222500-20222999')]
grn.to_csv('data/MSDC_network_evidence.csv',index=False,encoding='utf-8-sig')
print(grn[['variant_key','TF','gene','pct_in','log2FC','delta_pct']])
rows=[]; allf=[]
for sample,g in c.groupby('sample'):
 d=pd.read_csv(f'tmp/{sample}.depth.tsv',sep='\t')
 a=g.merge(d,how='left',on='key',validate='one_to_one')
 t=pd.read_csv(f'tmp/{sample}.local.tsv',sep='\t',names=['s','e','barcode'])
 t['s']+=1
 ndup=t.duplicated().sum()
 t=t.drop_duplicates()
 t=t[(t.s<=20222999)&(t.e>=20222500)].merge(g[['type','barcode']],on='barcode',validate='many_to_one')
 t['sample']=sample
 allf.append(t.drop(columns='barcode'))
 rows.append([sample,len(g),len(d),ndup,spearmanr(a.cisTopic_nr_frag,a.depth)[0],spearmanr(a.cisTopic_nr_acc,a.depth)[0]])
df=pd.DataFrame(rows,columns=['sample','n_cells','n_matched','locus_duplicates','rho_frag_depth','rho_acc_depth'])
print(df.round(3).to_string(index=False))
df['barcode_match_pct']=100*df.n_matched/df.n_cells
df.to_csv('data/library_qc.csv',index=False)
t=pd.concat(allf)
t=t.rename(columns={'s':'start_hg38','e':'end_hg38','type':'subtype'})
t.sort_values(['subtype','sample','start_hg38']).to_csv('data/overlapping_fragments.csv',index=False)
print(t.groupby('subtype').size(),len(t))

a=pd.read_csv(str(Path(os.environ['GWAS_RESULTS_ROOT']) / 'results/disease_supported/csv/p2g.csv'),dtype=str,keep_default_na=False)
a['input_csv_record']=np.arange(1,len(a)+1)
a=a[(a.raw_region=='chr13:20222500-20222999')&(a.subtype=='MSDC')&a.variant_key.isin(v.variant_key)&a.target_gene.isin(['GJB2','GJB6'])]
a=a.merge(v[['figure_id','variant_key']],on='variant_key',validate='many_to_one').sort_values(['figure_id','target_gene'])
a.to_csv('data/P2G_original_records.csv',index=False,encoding='utf-8-sig')
print(a[a.target_gene=='GJB2'][['figure_id','variant_key','hearing_class','hearing_conditions']].assign(hearing_conditions=lambda z:z.hearing_conditions.str.slice(0,120)).to_string(index=False))


# Hearing-associated variants | Compare strand-oriented reference and alternate sequence scores for Figure 7G.
"""Reconstruct strand-specific motif windows, independently enumerate null tails for the two chosen matrices."""
import numpy as np, pandas as pd
from pathlib import Path
dna=Path('data/hg38_chr13_20222401_20223100.txt').read_text().strip()
assert len(dna)==700
def rev(s):
 return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
vs=pd.read_csv('data/variants.csv')
hits=pd.read_csv('data/hits.csv')
orig=pd.read_csv('../grn_plot/tables/motif_evidence.csv')
orig=orig[(orig.peak=='chr13:20222500-20222999')&(orig.gene=='GJB2')&(orig.subtype=='MSDC')]
assert set(hits.SNP_id)==set(orig.variant_key)
results=[]; scan=[]
for rec in hits.itertuples():
 tf=rec.geneSymbol
 m=pd.read_csv('data/'+tf+'_log.csv',index_col=0).loc[list('ACGT')].values
 n=m.shape[1]
 # Null model uses independent uniform bases, exact for this fixed PWM.
 def sums(w):
  a=np.array([0.])
  for col in w.T:a=(a[:,None]+col).ravel()
  return np.sort(a)
 first=sums(m[:,:n//2]);last=sums(m[:,n//2:])
 def pval(x):
  return (len(last)-np.searchsorted(last,x-first-1e-8)).sum()/4**n
 def score(s):
  return sum(m['ACGT'.index(x),i] for i,x in enumerate(s))
 v=vs[vs.variant_key==rec.SNP_id].iloc[0]
 a,b=map(int,rec.offsets.split(':'))
 start,end=v.pos+a,v.pos+b
 assert n==end-start+1
 seq=dna[start-20222401:end-20222400]
 assert seq[-a]==v.ref
 alt=seq[:-a]+v.alt+seq[1-a:]
 # Orient both alleles to the same motif strand before scoring.
 if rec.strand=='-':seq,alt=rev(seq),rev(alt)
 print(tf,start,end,seq,alt,score(seq),score(alt),rec.scoreRef,rec.scoreAlt)
 assert np.allclose([score(seq),score(alt)],[rec.scoreRef,rec.scoreAlt],atol=1e-6)
 print('P matches:',pval(score(seq)),pval(score(alt)))
 assert abs(pval(score(seq))-rec.Refpvalue)<1e-6 and abs(pval(score(alt))-rec.Altpvalue)<1e-5
 delta=rec.pctAlt-rec.pctRef
 assert abs(delta-orig.loc[orig.variant_key==v.variant_key,'delta_pct'].iloc[0])<1e-7
 results.append(dict(TF=tf,matrix=rec.providerId,source=rec.dataSource,variant=v.variant_key,start=start,end=end,strand=rec.strand,REF_motif=seq,ALT_motif=alt,REF_score=rec.scoreRef,ALT_score=rec.scoreAlt,ref_match_p=rec.Refpvalue,alt_match_p=rec.Altpvalue,ref_pct=rec.pctRef,alt_pct=rec.pctAlt,delta_pct=delta,effect=rec.effect))
 # Include edge-spanning motifs, treating each alternate allele separately.
 for r in [None,*vs.itertuples()]:
  if r is None:
   seqv=dna; pos=np.arange(20222401,20223101);tag='reference'
  else:
   j=r.pos-20222401
   seqv=dna[:j]+r.alt+dna[j+len(r.ref):]
   pos=np.r_[np.arange(20222401,r.pos),[r.pos]*len(r.alt),np.arange(r.pos+len(r.ref),20223101)]
   tag=r.variant_key
  for i in range(len(seqv)-n+1):
   lo,hi=pos[i],pos[i+n-1]
   if hi<20222500 or lo>20222999:continue
   if r is not None and (r.pos>hi or r.pos+len(r.ref)-1<lo):continue
   window=seqv[i:i+n]
   for strand,ss in [('+',window),('-',rev(window))]:
    val=score(ss)
    scan.append([tf,rec.providerId,tag,lo,hi,strand,ss,val])
 # Evaluate high-scoring windows until the first failure in decreasing score order.
 rows=sorted([row for row in scan if row[0]==tf],key=lambda x:-x[7])
 for row in rows:
  x=pval(row[7])
  if x>1e-4:break
  row.append(x)
  print('hit',row)
d=pd.DataFrame(scan,columns=['TF','matrix','allele','start','end','strand','sequence','score','P_if_le_1e_4'])
d.to_csv('data/scanned_windows.csv.gz',index=False)
d[d.P_if_le_1e_4.notna()].to_csv('data/significant_windows.csv',index=False)
pd.DataFrame(results).to_csv('data/motif_comparison.csv',index=False)
print('Scan verified')

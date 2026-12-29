# Hearing-associated variants | Render the GJB locus and allele-specific motif views for Figures 7F-G.
"""Publication panels. Coordinates in points. Reads only the final data/ folder."""
import os
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.patches import Rectangle,PathPatch
from matplotlib.textpath import TextPath
from matplotlib.path import Path as P
from matplotlib.transforms import Affine2D
os.chdir(Path(__file__).resolve().parents[1])
Path('figures').mkdir(exist_ok=True)
for f in ['arial','arialbd']:
 p=Path(os.environ["ARIAL_FONT_DIR"])/(f+'.ttf')
 if p.exists():fm.fontManager.addfont(p)
fm.findfont('Arial',fallback_to_default=False)
mpl.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'svg.fonttype':'none','path.simplify':False})
def read(n):return pd.read_csv('data/'+n+'.csv')
stats=read('track_summary')
genes=read('gene_models')
p2g=read('P2G').drop_duplicates('target_gene').set_index('target_gene')
vs=read('variant_map')
motifs=read('motif_comparison')
traces=[read('overview'),read('local')]
ink='#162B3E'; muted='#496071'; quiet='#DAE2E7'; warm='#FEF0CF'; dark='#86561E'
tfcol={'BACH2':'#017C76','SOX2':'#AB4830'}
bases=dict(A='#1D9163',C='#2A67B1',G='#D38B19',T='#C44748')
site={int(r.variant.split(':')[1]):r.TF for r in motifs.itertuples()}
def text(x,y,s,sz=7,c=ink,b=False,ha='left',it=False):
 a=ax.text(x,y,str(s),ha=ha,va='center',fontweight='bold' if b else 'normal',fontsize=sz,color=c,fontstyle='italic' if it else 'normal',zorder=8)
 labels.append(a)
def line(x,y,u,w,c=quiet,lw=.45,style='-',z=2):
 ax.plot([x,u],[y,w],c=c,lw=lw,ls=style,solid_capstyle='butt',zorder=z)
def box(x,y,w,h,c,z=0):
 ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',zorder=z))
def arc(x,y,x2,y2,h,c):
 path=P([(x,y),(x,y-h),(x2,y2-h),(x2,y2)],[1,4,4,4])
 ax.add_patch(PathPatch(path,fill=False,edgecolor=c,lw=.95,zorder=4))
def logo(r,x,y,w):
 # Draw the frequency logo in the matrix orientation, using information content in bits.
 m=pd.read_csv('data/'+r.TF+'_matrix.csv',index_col=0).loc[list('ACGT')].values
 n=m.shape[1]; dx=w/n
 assert len(r.REF_motif)==n
 color=tfcol[r.TF]
 k=next(i for i,(a,b) in enumerate(zip(r.REF_motif,r.ALT_motif)) if a!=b)
 box(x+k*dx,y+21,dx,59,'#DDF4EE' if r.TF=='BACH2' else '#FBE7DF')
 text(x-24,y,r.TF,7,color,True)
 text(x+10,y,r.matrix,6.5,muted)
 text(x+w,y,('Stronger' if r.delta_pct>0 else 'Weaker')+'   Δpct '+format(r.delta_pct,'+.4f'),7,color,True,'right')
 text(x-24,y+12,f'chr13:{r.start:,}–{r.end:,}  ({r.strand})',6.5,muted)
 text(x+w,y+12,'5′ to 3′ on motif strand',6,muted,ha='right')
 line(x,y+23,x,y+54,muted)
 text(x-4,y+23,'2',6,muted,ha='right');text(x-4,y+54,'0',6,muted,ha='right')
 text(x-23,y+38,'bits',6,muted)
 line(x,y+54,x+w,y+54,muted)
 for j,p in enumerate(m.T):
  h=2+sum(q*np.log2(q) for q in p if q>0)
  bottom=y+54
  for index in np.argsort(p):
   base='ACGT'[index];height=p[index]*h*15.5
   if height<.06:continue
   path=TextPath((0,0),base,size=1,prop=fm.FontProperties(family='Arial',weight='bold'))
   bb=path.get_extents()
   trans=Affine2D().translate(-bb.x0,-bb.y0).scale(dx*.88/bb.width,-height/bb.height).translate(x+(j+.06)*dx,bottom)
   ax.add_patch(PathPatch(path,fc=bases[base],lw=0,transform=trans+ax.transData,zorder=5))
   bottom-=height
 for j,(label,seq) in enumerate([('REF',r.REF_motif),('ALT',r.ALT_motif)]):
  yy=y+63+j*11;text(x-23,yy,label,6.5,muted,True)
  for i,a in enumerate(seq):text(x+(i+.5)*dx,yy,a,7,color if i==k else ink,i==k,'center')
 text(x-23,y+90,'PWM score',6.5,muted)
 text(x+20,y+90,f'{r.REF_score:.2f}  →  {r.ALT_score:.2f}',7,ink,True)
 text(x+87,y+90,'Match P',6.5,muted)
 text(x+w,y+90,f'{r.ref_match_p:.2g}  →  {r.alt_match_p:.2g}',6.5,ink,False,'right')

left,right=20222500,20222999
W=518
# All tracks in a genomic window share a single linear CPM scale.
def at(x0,x1,lo,hi):
 return lambda p: x0+(p-lo)/(hi-lo)*(x1-x0)

def panel_tracks(i,x0,x1,top,step):
 trace=traces[i]
 x=trace.chr13_position.to_numpy()
 X=at(x0,x1,x[0],x[-1])
 u=np.ceil(trace[stats.subtype.tolist()].to_numpy().max()*(10 if i else 2))/(10 if i else 2)
 base=top+len(stats)*step
 box(X(left-.5),top,X(right+.5)-X(left-.5),base-top+1,warm)
 box(X(left-.5),top-3,X(right+.5)-X(left-.5),2,'#D89A36',3)
 text(x0,12,['GJB2 / GJB6 locus','MSDC-linked cCRE'][i],7,ink,True)
 text(x1,12,f'ATAC   0–{u:g} CPM',6.5,muted,False,'right')
 if not i:
  text(9,12,'A',7,ink,True)
  text(x0,24,'chr13:20,175,000–20,245,000  (hg38)',6.5,muted)
  text(X((left+right)/2),24,'cCRE',6.5,dark,True,'center')
 else:
  text(x0-12,12,'B',7,ink,True)
  text(x0,24,'chr13:20,222,000–20,223,500',6.5,muted)
  text(x1,24,'500 bp',6.5,dark,True,'right')
  for bp,tf in site.items():line(X(bp),top,X(bp),base+1,tfcol[tf],.5,(0,(2,1.5)),5)
 for j,r in enumerate(stats.itertuples()):
  y=top+step*(j+1)
  yy=trace[r.subtype].to_numpy()*(step-1.4)/u
  line(x0,y,x1,y,'#CAD6DC',.34,'-',1)
  ax.fill_between(X(x),y-yy,y,facecolor=r.color,linewidth=0,zorder=3)
  # Darken only the contour, preserving the original subtype palette.
  d=np.array(mpl.colors.to_rgb(r.color))*.74
  ax.plot(X(x),np.where(yy>.0001,y-yy,np.nan),color=d,lw=.38,zorder=4)
  if i==0:
   text(x0-6,y-step*.43,r.subtype,6.5,ink,j==0,'right')
   box(7.5,y-step+3,2.6,step-5.5,r.color,1)
 if i==1:
  p=stats.iloc[0]; peak=X(p.summit_hg38)
  yy=top+step-(step-1.4)*p.max_smoothed_CPM/u
  line(peak,yy,peak+12,top-10,muted,.45,'-',6)
  text(peak+14,top-10,f'{p.summit_hg38:,}',6,muted,True)
 for pos in ([20180000,20200000,20220000,20240000] if not i else [20222000,20222500,20223000,20223500]):
  line(X(pos),base,X(pos),base+3,muted)
  ha='left' if pos==x[0] else ('right' if pos==x[-1] else 'center')
  s=(f'{pos/1e6:.2f} Mb' if not i else f'{pos:,}')
  text(X(pos),base+8,s,6,muted,ha=ha)
 return X

def models(X,y):
 mid=X((left+right)/2)
 box(X(left),y+2,X(right)-X(left),45,warm)
 for i,(gene,c) in enumerate([('GJB2','#265782'),('GJB6','#694F82')]):
  d=genes[genes.gene==gene]
  tr=d[d.feature=='transcript'].iloc[0]
  t=X(tr.end)
  arc(t,y+29,mid,y+29,24 if i==0 else 17,c)
  val=p2g.loc[gene,'p2g_correlation']
  text((t+mid)*.5,y+(3 if i==0 else 8),f'r = {val:.3f}',6.5,c,True,'center')
  line(X(tr.start),y+37,t,y+37,c,.6)
  for k in np.arange(X(tr.start)+4,t-1,6):
   line(k,y+35.6,k-2,y+37,c);line(k,y+38.4,k-2,y+37,c)
  for r in d[d.feature!='transcript'].itertuples():
   h=7 if r.feature=='CDS' else 4
   box(X(r.start),y+37-h/2,max(.75,X(r.end)-X(r.start)),h,c,4)
  text((X(tr.start)+t)/2,y+48,'←  '+gene,7,c,True,'center')
 box(mid-1.6,y+27,3.2,4,'#CE8824',5)
 text(8,y+21,'P2G',6.5,muted,True)
 text(8,y+37,'Genes',6.5,muted,True)

def zoom(X,y):
 x0,x1=272,509
 XX=at(x0,x1,left-.5,right+.5)
 line(X(left-.5),y-1,x0,y+13,'#C69346',.45)
 line(X(right+.5),y-1,x1,y+13,'#C69346',.45)
 box(x0,y+13,x1-x0,5,'#EBC175')
 text((x0+x1)/2,y+5,'chr13:20,222,500–20,222,999',6.5,dark,True,'center')
 cut=XX(20222697.5)
 box(x0,y+24,cut-x0,6,'#CFC4DA')
 box(cut,y+23,x1-cut,8,'#8B75A5')
 text((cut+x0)/2,y+39,'GJB6   3′ UTR',6.5,'#694F82',True,'center')
 text((cut+x1)/2,y+39,'GJB6   CDS',6.5,'#694F82',True,'center')
 for r in motifs.itertuples():
  a,b=XX(r.start-.5),XX(r.end+.5)
  box(a,y+14,b-a,3,tfcol[r.TF],4)
  k=XX(int(r.variant.split(':')[1]))
  line(k,y+10,k,y+32,tfcol[r.TF],.8,'-',5)
 text((x0+x1)/2,y+50,'←   ENST00000647029.1',6,muted,ha='center')

def variants(y,all_sites):
 x0,x1=55,501
 X=at(x0,x1,left-.5,right+.5)
 line(8,y-13,510,y-13,quiet,.6)
 text(9,y,'C',7,ink,True)
 text(24,y,'cCRE variants' if all_sites else 'Motif-associated variants',7,ink,True)
 text(510,y,'hg38    chr13:20,222,500–20,222,999',6.5,muted,ha='right')
 yy=y+16
 box(x0,yy-2.5,x1-x0,5,'#F1DBAC')
 for r in motifs.itertuples():
  a,b=X(r.start-.5),X(r.end+.5)
  box(a,yy-2.5,b-a,5,tfcol[r.TF],4)
 text(9,yy,'Motifs',6.5,muted)
 # Lines start at the precise base. Only the printed labels are displaced.
 labelx=np.array([60,206,258,297,318,338,366,382,399,415,459,478,497])
 for r in vs.itertuples():
  bp=r.pos
  if not all_sites and not r.is_focus:continue
  col=tfcol.get(site.get(bp),muted)
  k=X(bp)
  end=labelx[r.figure_id-1] if all_sites else k
  line(k,yy-6,k,yy+5,col,.7,'-',6)
  line(k,yy+5,end,yy+14,col,.55,'-',6)
  if all_sites:
   text(end,yy+19,r.figure_id,7,col,r.is_focus,'center')
   i=r.figure_id-1
   xo=13+100*(i%5);yo=yy+34+11.5*(i//5)
   text(xo+7,yo,r.figure_id,6.5,col,True,'right')
   text(xo+12,yo,f'{bp:,}  {r.ref}>{r.alt}',6.5,col,r.is_focus)
  else:
   text(end,yy+20,f'{r.MSDC_Motif_TF}    {bp:,}  {r.ref}>{r.alt}',7,col,True,'center')
 if all_sites:
  for i,(tf,c) in enumerate(tfcol.items()):
   box(359+i*71,yy+54,9,4,c,3)
   text(371+i*71,yy+56,tf,6.5,c,True)
 return yy+(74 if all_sites else 37)

for all_sites,tag in [(False,'main_2'),(True,'supplement_13')]:
 labels=[]
 top=36;step=14.0
 region_y=top+len(stats)*step+16
 vy=region_y+75
 logo_y=vy+16+(74 if all_sites else 37)+19
 H=logo_y+124
 fig=plt.figure(figsize=(W/72,H/72),dpi=144,facecolor='white')
 ax=fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0))
 ax.axis('off')
 A=panel_tracks(0,55,249,top,step)
 B=panel_tracks(1,272,509,top,step)
 models(A,region_y)
 zoom(B,region_y)
 yy=variants(vy,all_sites)
 line(8,yy-4,510,yy-4,quiet,.6)
 text(9,yy+4,'D',7,ink,True)
 text(24,yy+4,'Predicted motif matches',7,ink,True)
 text(509,yy+4,'Per-window P ≤ 0.0001',6.5,muted,ha='right')
 line(259,logo_y-5,259,logo_y+97,quiet,.5)
 for i,r in enumerate(motifs.sort_values('TF').itertuples()):logo(r,36+262*i,logo_y,211)
 text(9,H-11,'Δpct = ALT − REF relative motif score',6.5,muted)
 text(509,H-11,'SOX2 is shown on the reverse strand   (T>C on chr13, A>G in motif)',6.5,muted,ha='right')
 fig.canvas.draw()
 renderer=fig.canvas.get_renderer()
 bbs=[t.get_window_extent(renderer) for t in labels]
 for i,b in enumerate(bbs):
  assert b.x0>=0 and b.y0>=0 and b.x1<=fig.bbox.x1+.1 and b.y1<=fig.bbox.y1+.1,labels[i].get_text()
  for j in range(i):
   if b.shrunk(.98,.90).overlaps(bbs[j].shrunk(.98,.90)):
    print('Check spacing',labels[i].get_text(),labels[j].get_text())
 stem='figures/MSDC_GJB2_'+tag
 for ext,dpi in [('.pdf',600),('.svg',600),('.png',600),('_preview.png',165)]:
  fig.savefig(stem+ext,dpi=dpi,facecolor='white')
 plt.close(fig)
 print(stem,'points:',W,H)


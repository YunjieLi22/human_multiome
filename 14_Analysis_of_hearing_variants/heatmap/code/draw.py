# Hearing-associated variants | Draw paired accessibility and expression heatmaps for Figure 7D.
import os
from pathlib import Path
os.chdir(Path(__file__).resolve().parents[1])
import numpy as np, pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
from matplotlib.colors import LinearSegmentedColormap as CM
from matplotlib.collections import PolyCollection
from PIL import Image
import subprocess
for f in ['arial','arialbd']:
 path=Path(os.environ['ARIAL_FONT_DIR']) / (f+'.ttf')
 if path.exists():fm.fontManager.addfont(path)
fm.findfont('Arial',fallback_to_default=False)
mpl.rcParams.update({'font.family':'Arial','font.size':6,'pdf.fonttype':42})
T=dict(pd.read_csv('data/cell_colors.tsv',sep='\t').values)
C=dict(zip(['Splice','Frameshift/Start/Stop','Missense','Synonymous','Noncoding','Other'],['#006b76','#db7a39','#bc4575','#5b91ce','#8b9b39','#8392a5']))
green=CM.from_list('ccre',['#bbebc6','#48b18b','#006555','#003e37'])
rna=CM.from_list('rna',['#4575b4','#74add1','#abd9e9','#e0f3f8','#fee090','#fdae61','#f46d43','#d73027'])
gray='#edf0f3';blue='#93c9ed';cap=23
def draw(name):
 prefix='data/'+name+'_2_'
 m=pd.read_csv(prefix+'index.csv',keep_default_na=False)
 def read(field):
  d=pd.read_csv(prefix+field+'.csv',index_col=0)
  assert list(d.index)==list(T) and list(d.columns)==list(m.column.astype(str))
  return d.to_numpy()
 A,O,R=map(read,['mlog10p','open','rna'])
 assert O.dtype==bool and not m.duplicated(['variant','peak']).any()
 fig=plt.figure(figsize=(4,2),dpi=144)
 ax=fig.add_axes([0,0,1,1],xlim=(0,288),ylim=(144,0));ax.axis('off')
 boxes=[];colors=[];labels=[]
 def box(x,y,w,h,c):
  boxes.append([(x,y),(x+w,y),(x+w,y+h),(x,y+h)]);colors.append(c)
 def txt(x,y,t,a='left'):
  labels.append(ax.text(x,y,t,va='center',ha=a,color='#112a40'))
 def strip(x,y,h,L):
  start=0
  for k in range(1,len(L)+1):
   if k==len(L) or L[k]!=L[start]:
    box(x+start*121/len(L),y,121*(k-start)/len(L),h,L[start]);start=k
 txt(36,4.5,'GDC6','right');txt(36,11.5,'cCRE type','right')
 for j,x in enumerate([39,165]):
  strip(x,2,5,[C[c] for c in m.GDC6])
  strip(x,9,5,[T.get(c,'#484848') for c in m.subtype])
  for i,t in enumerate(T):
   y=16+i*6.45
   if j==0:
    box(1,y,1.6,6.45,T[t]);txt(36,y+3.225,t,'right')
    L=[green(float(min(1,v/cap))) if np.isfinite(v) else blue if o else gray for v,o in zip(A[i],O[i])]
   else:L=[rna(float(np.clip((v+2)/4,0,1))) for v in R[i]]
   strip(x,y,6.45,L)
 for x,pal,values in [(39,green,['0','11.5','≥23']),(165,rna,['−2','0','2'])]:
  for k in range(100):box(x+.6*k,116,.61,4,pal(k/99))
  for k,v in enumerate(values):txt(x+30*k,124,v,['left','center','right'][k])
 txt(2,118,'mlog10p')
 txt(231,118,'Mean RNA Z-score')
 for y,c,label in [(117,gray,'Undetected / NA'),(124,blue,'Other accessible')]:
  box(105,y-2.3,5,4.6,c);txt(112,y,label)
 for x,c in zip([2,43,106,155,199,248],C):
  box(x,133,5,5,C[c])
  txt(x+6.5,135.5,c.replace('Frameshift','FS').replace('Synonymous','Synon.').replace('Noncoding','Noncod.')+' '+str(sum(m.GDC6==c)))
 fig.canvas.draw()
 bb=[a.get_window_extent() for a in labels]
 for i,b in enumerate(bb):
  assert fig.bbox.contains(b.x0,b.y0) and fig.bbox.contains(b.x1,b.y1),labels[i].get_text()
  for k in range(i):assert not b.overlaps(bb[k]),(labels[k].get_text(),labels[i].get_text())
 ax.add_collection(PolyCollection(boxes,facecolors=colors,edgecolors='none',antialiased=False))
 f='pdf/'+name+'_B2.pdf'
 fig.savefig(f)
 fig.savefig('png/'+name+'_B2.png',dpi=600)
 fig.savefig('preview/'+name+'.png',dpi=260)
 plt.close(fig)
 assert b'Arial' in Path(f).read_bytes()
 assert '288 x 144 pts' in subprocess.check_output(['pdfinfo',f]).decode()
 with Image.open('png/'+name+'_B2.png') as im:
  assert im.size==(2400,1200)
  im.verify()
 print(name,len(m),'PASS')
 return f
for folder in ("pdf", "png", "preview"):
 Path(folder).mkdir(exist_ok=True)
files=[draw(n) for n in pd.read_csv('data/summary.csv').group]
subprocess.run(['pdfunite',*files,'B2_atlas.pdf'],check=True)

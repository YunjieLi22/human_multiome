# Hearing-associated variants | Render the subtype regulatory networks for Figure 7E.
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Circle,Polygon
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
import os
out=Path('tables')
font=FontProperties(fname=os.getenv('ARIAL_TTF','arial.ttf'))
assert font.get_name()=='Arial'
mpl.rcParams['pdf.fonttype']=42
import json
from scipy.optimize import linear_sum_assignment
root=Path(__file__).resolve().parent
groups,types,obs,_,raw,_=json.loads((root/'../data_select/data.json').read_text())
versions=['strong_expressed_TFs','motif_TF']
glab=['Syndromic','Nonsyndromic']
v=pd.read_csv(out/'variant_paths.csv')
ev=pd.read_csv(out/'motif_evidence.csv')
# Accept both archived source labels and newly exported English labels.
group_labels = dict(zip(groups, glab))
for table in (v, ev):
    table["group"] = table["group"].replace(group_labels)
rna=pd.read_csv(out/'expression.csv')
def joined(x):return ' | '.join(sorted(set(x)))

def draw(d,meta,subedges):
 exp=rna[rna.subtype==meta['subtype']].set_index('symbol')
 e=pd.DataFrame(subedges,columns=['source_type','source','target','weak'])
 e['target_type']=np.where(e.source_type=='TF','peak','gene')
 n=pd.DataFrame([dict(role=role,label=x) for role in ['TF','peak','gene'] for x in d[role].unique()],columns=['role','label']).set_index(['role','label'])
 sample='13_HC_Nonsyndromic_strong' in meta['file']
 if sample:
  p=[next(x for x in n.loc['peak'].index if x.startswith('chr'+s+'-')) for s in '10:100781000 10:101030000 19:36005000 11:710000 5:146339500 6:35805500 11:17386000 2:26484000 2:26558500 10:71396500 17:18118500'.split()]
  t='STAT3 EBF1 ZEB1 BACH2 HES6 TCF4 ID4 PBX3 RXRA PAX2 NFATC3'.split()
  g=list(dict.fromkeys(y for x in p for y in e.loc[e.source==x,'target']))
 else:
  p=sorted(d.peak.unique())
  t=sorted(d.TF.unique())
  g=sorted(d.gene.unique())
 # Assign neighbouring TFs and genes to circular slots with the shortest angular distance.
 def slots(names,role):
  if not names:return {}
  if len(p)==1 and role=='peak':return {p[0]:0}
  if role=='peak' or sample:
   return {x:90-i*360/len(names)-(.75*360/28 if role=='gene' else 0) for i,x in enumerate(names)}
  if role=='gene' and len(p)>1:
   # Keep multi-target peaks close to their targets, with a minimum label separation.
   bins={pk:[] for pk in p}
   for x in names:
    choices=list(d.loc[d.gene==x,'peak'].unique())
    bins[min(choices,key=lambda pk:len(bins[pk]))].append(x)
   if max(map(len,bins.values()))*10<360/len(p):
    return {x:90-360*i/len(p)-(j-(len(items)-1)/2)*min(17,310/len(p)/len(items))
            for i,items in enumerate(bins.values()) for j,x in enumerate(items)}
  target=np.array([np.mean([np.exp(2j*np.pi*p.index(pk)/len(p)) for pk in d.loc[d[role]==x,'peak'].unique()]) for x in names])
  phases=np.arange(len(names))/len(names) if len(p)>1 else np.linspace(-1,1,len(names))*min(.39,.041*(len(names)-1))
  best=np.inf
  for off in np.linspace(0,1/len(names),16,endpoint=False) if len(p)>1 else [0]:
   points=np.exp(2j*np.pi*(phases+off))
   cost=np.abs(target[:,None]-points)**2
   i,j=linear_sum_assignment(cost)
   if cost[i,j].sum()<best:
    best=cost[i,j].sum()
    result=dict(zip(names,(0 if len(p)==1 else 90)-360*(phases[j]+off)))
  return result
 rin=36 if len(t)<=11 else 46
 fig=plt.figure(figsize=(4,4),dpi=144)
 ax=fig.add_axes([0,0,1,1],xlim=(0,288),ylim=(0,288))
 ax.axis('off')
 ink='#212D37'
 tc=LinearSegmentedColormap.from_list('tf',['#83cdd5','#2784b5','#354894','#28175d'])
 gc=LinearSegmentedColormap.from_list('gene',['#e6a334','#ec752c','#bb303a','#701840'])
 texts=[]
 def text(x,y,s,size=6,**kw):
  texts.append(ax.text(x,y,s,fontproperties=font,fontsize=size,color=ink,ha=kw.pop('ha','center'),va='center',zorder=8,**kw))
 def circle(x,y,r,fc,ec='white',lw=.38):
  ax.add_patch(Circle((x,y),r,fc=fc,ec=ec,lw=lw,zorder=5))
 def tri(x,y):
  ax.add_patch(Polygon([(x,y+3.25),(x-3,y-2.25),(x+3,y-2.25)],fc='white',ec=ink,lw=.85,zorder=5))
 def radius(pct):return np.sqrt(1.35**2+(4.7**2-1.35**2)*pct/100)
 def unit(angle):
  return np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))])
 center=np.array([144,159])
 pos={}
 for role,names,r in [('TF',t,rin),('peak',p,61),('gene',g,94 if sample else 92)]:
  for x,angle in slots(names,role).items():
   u=unit(angle)
   loc=center+r*u
   pos[role,x]=loc
 
   if role=='peak':
    tri(*loc)
    start,end=x.split('-')
    text(*(center+73*u),start+'-'+chr(10)+end,5,rotation=(angle%180)-90,rotation_mode='anchor',linespacing=1.02)
    continue
   rad=radius(exp.loc[x].pct_in)
   tf=role=='TF'
   if tf:circle(*loc,rad,tc((exp.loc[x].log2FC-.25)/2.25),'none',0)
   else:circle(*loc,rad-.48,'white',gc(exp.loc[x].log2_1p_mean_CP10K/6),.96)
   flip=u[0]<-1e-6
   text(*(loc+u*(-6 if tf else 6)),x,6 if tf or (not sample and len(x)>=6) else 7,ha='right' if flip!=tf else 'left',rotation=angle+(180 if flip else 0),rotation_mode='anchor')
 assert set(pos)==set(n.index)
 for z in e.itertuples():
  a=pos[z.source_type,z.source]
  b=pos[z.target_type,z.target]
  tf=z.source_type=='TF'
  if tf:
   ang=np.arctan2(*(a-center)[::-1])
   delta=(np.arctan2(*(b-center)[::-1])-ang+np.pi)%(np.pi*2)-np.pi
   w=np.linspace(0,1,110)
   theta=ang+delta*(3*w*w-2*w**3)
   r=rin+(61-rin)*w+min(abs(delta),2)*2.0*np.sin(w*np.pi)
   if not sample:
    r=rin+5*(1-(1-w)**10)+(61-rin-9)*w+4*w**10
   path=center+np.column_stack([np.cos(theta)*r,np.sin(theta)*r])
  else:
   ang=np.arctan2(*(a-center)[::-1])
   delta=(np.arctan2(*(b-center)[::-1])-ang+np.pi)%(np.pi*2)-np.pi
   w=np.linspace(0,1,100)
   theta=ang+delta*(3*w*w-2*w**3)
   r=81+13*w if sample else 81+6*w+5*w**12
   path=center+np.column_stack([np.cos(theta)*r,np.sin(theta)*r])
  assert np.allclose(path[0],a if tf else center+(a-center)*81/61) and np.allclose(path[-1],b),z
  ax.plot(*path.T,lw=.56,c='#b94a36' if z.weak else '#7293b5' if tf else '#899aa4',ls='--' if z.weak else '-',zorder=1)
 for x,cmap,label,lim in [(12,tc,'TF log2FC',['0.25','2.5']),(211,gc,'Gene expression',['0','6'])]:
  text(x+32.5,26,label)
  ax.imshow(np.arange(256)[None,:],extent=(x,x+65,13,17),aspect='auto',cmap=cmap)
  text(x,7,lim[0]);text(x+65,7,lim[1])
 text(124,26,'Cells expressing (%)')
 for x,pct in zip([98,123,148],[5,50,100]):
  circle(x-5.5,15,radius(pct),'#3875a4','none',0)
  circle(x+5.5,15,radius(pct)-.48,'white','#d66d32',.96)
  text(x,5.5,str(pct))
 tri(181,15);text(181,26,'Peak')
 if d.empty:
  text(144,162,'No qualifying TF–peak–gene links',7)
  text(144,148,meta['status'])
 if e.weak.any():text(144,35,'Dashed: weak motif effect')
 fig.canvas.draw()
 for tx in texts:
  b=tx.get_window_extent().transformed(ax.transData.inverted())
  assert min(b.x0,b.y0)>0 and max(b.x1,b.y1)<288,(meta['file'],tx.get_text(),b)
 fig.savefig(meta['file'],metadata={'Title':Path(meta['file']).stem})
 plt.close(fig)
 
summary=[]
nodes=[]
edges=[]
for gi,g in enumerate(glab):
    for ti,t in enumerate(types,1):
        for vi,version in enumerate(versions):
            d=v[(v.group==g)&(v.subtype==t)&(v.version==version)]
            e=ev[(ev.group==g)&(ev.subtype==t)&(ev.version==version)]
            folder=Path('pdf')/glab[gi]/version
            folder.mkdir(exist_ok=True,parents=True)
            pdf=folder/f"{ti:02d}_{t.replace('/','_').replace(' ','_')}_{glab[gi]}_{version}.pdf"
            meta=dict(group=g,subtype=t,version=version,file=str(pdf))
            subedges=[]
            for role in ['TF','peak','gene']:
                for label,z in d.groupby(role):
                    info=dict(meta,role=role,label=label,n_variants=z.variant_key.nunique())
                    if role=='TF':
                        info.update(z.iloc[0][['pct_in','log2FC']].to_dict())
                    if role=='gene':
                        info['pct_in']=rna.loc[(rna.subtype==t)&(rna.symbol==label),'pct_in'].item()
                        info.update(z.iloc[0][['mean_CP10K','log2_1p_mean_CP10K']].to_dict())
                    nodes.append(info)
            for a,b in [('TF','peak'),('peak','gene')]:
                for (x,y),z in e.groupby([a,b]):
                    weak=a=='TF' and set(z.effect)=={'weak'}
                    subedges.append((a,x,y,weak))
                    edges.append(dict(meta,source_type=a,source=x,target_type=b,target=y,
                                      n_variants=z.variant_key.nunique(),variant_keys=joined(z.variant_key),
                                      motif_effect=joined(z.effect) if a=='TF' else ''))
            status='Plotted'
            if d.empty:
                if not any(r[1]==gi and r[2]==t for r in raw):
                    status='No P2G candidates in this disease group and subtype.'
                elif not any(r[0]==vi and r[1]==gi and r[2]==t for r in obs):
                    status='No TFs in this category for the available P2G candidates.'
                else:
                    status='No TFs with both expression thresholds met in this category.'
            meta.update(variants=d.variant_key.nunique(),TFs=d.TF.nunique(),peaks=d.peak.nunique(),genes=d.gene.nunique(),
                        TF_peak=sum(x[0]=='TF' for x in subedges),peak_gene=sum(x[0]=='peak' for x in subedges),
                        variant_paths=len(d),status=status)
            if status=='No TFs with both expression thresholds met in this category.':
                meta['file']=''
            else:
                draw(d,meta,subedges)
            summary.append(meta)
            if meta['file']: print(pdf,len(d))
for name,data in [('network_summary',summary),('nodes',nodes),('edges',edges)]:
    pd.DataFrame(data).to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig')
print('Plots saved',sum(bool(m['file']) for m in summary),len(nodes),len(edges))


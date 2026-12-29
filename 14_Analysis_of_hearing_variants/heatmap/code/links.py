# Hearing-associated variants | Extract variant, peak and target relationships from the prepared workbook.
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile
import pandas as pd

T=['HC','ISC/IDC','OSC/HeC','KOC','MC','MPC','MSDC','SDC','FPC','Mitotic FPC','RPC','Mitotic RPC','RC','RMC1','RMC2']
def rows(file,ix,head):
 with ZipFile(Path('../data')/(file+'_P2G_GDC6.xlsx')) as z:
  for _,row in ET.iterparse(z.open('xl/worksheets/sheet%d.xml'%ix)):
   if not row.tag.endswith('}row'):continue
   i=int(row.get('r'))
   if i>head:
    r={x.get('r')[:-len(str(i))]:''.join(x.itertext()) for x in row}
    yield r
   row.clear()
def expand(file,ix,expected):
 keys=set(); result=[]
 for r in rows(file,ix,7 if file=='cochlea' else 1):
  targets=set(map(str.strip,r['P' if file=='cochlea' else 'A'].split('|')))
  found=set()
  for s in r['AA'].split(' || '):
   p,g=re.match(r'^(.+?) -> (.+?) \[',s).groups()
   if g not in targets:continue
   found.add(g)
   def extract(field):
    m=re.search('; '+field+r': ([^;\]]+)',s)
    return m[1].split(' | ') if m else []
   cells=extract('cCRE')
   assert cells,(r['B'],s)
   for c in cells:
    t,peak=c.split('=')
    assert peak==p,(peak,p)
    op,ex=extract('Open'),extract('Gene expressed')
    assert set(op+ex+[t])<=set(T)
    result.append((r['B'],p,g,t,r['AU'],r.get('AF',''),r.get('C',''),' | '.join(op),' | '.join(ex)))
  assert targets==found,(targets,found,r['B'])
  keys.add(r['B'])
 assert len(keys)==expected
 return result
def unique(records):
 d={}
 for r in records:
  assert d.setdefault(r[:4],r)==r
 return list(d.values())

def load_links():
    # Expand source records, then retain the final variant–peak grouping.
    cochlea = unique(expand('cochlea', 1, 9515))
    syndromic = unique(expand('loss_gene', 1, 113))
    nonsyndromic = unique(expand('loss_gene', 2, 972))
    columns = ['variant','peak','target','subtype','GDC6','GDC_symbol','rsID','Open','Expressed']
    consequences = ['Splice','Frameshift/Start/Stop','Missense','Synonymous','Noncoding','Other']
    def frame(rows):
        ordered = sorted(rows, key=lambda r: (T.index(r[3]), consequences.index(r[4]), r[2], r[1], r[0]))
        return pd.DataFrame(ordered, columns=columns)
    return {name: frame(rows) for name, rows in [
        ('cochlea_All', cochlea),
        ('loss_gene_syndromic_All', syndromic),
        ('loss_gene_nonsyndromic_All', nonsyndromic),
        ('loss_gene_total_All', unique(syndromic + nonsyndromic)),
    ]}

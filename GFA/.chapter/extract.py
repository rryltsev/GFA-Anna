from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import os,hashlib,copy
from lxml import etree as et
here=Path(__file__).resolve().parent
src=Path(os.environ['SOURCE'])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='cf2d1f68eb4485a4a1db59ee485d04d13f6286cb38f1d9993ffd32fd04fdac6d'
def xml(root):
 return et.tostring(root,xml_declaration=True,encoding='UTF-8',standalone=True)
with ZipFile(src) as z:
 p=et.fromstring(z.read('word/document.xml'))
 b=p[0]
 last=b.find('.//{*}sectPr')
 print('last',len(b))
 used={'styles','settings','fontTable','webSettings','theme','numbering','header'}
 with (here/'parts.tsv').open('w',encoding='utf-8') as out:
  for file in z.namelist():
   data=z.read(file)
   print(file,len(data),hashlib.sha256(data).hexdigest(),sep='\t',file=out)
 for typ in ('template','exemplar'):
  d=copy.deepcopy(p);body=d[0]
  for item in list(body):body.remove(item)
  if typ=='exemplar':
   for i in range(1843,1851):body.append(copy.deepcopy(b[i]))
  body.append(copy.deepcopy(last))
  rel=et.fromstring(z.read('word/_rels/document.xml.rels'))
  files=set()
  for a in list(rel):
   k=a.get('Type').rsplit('/',1)[1]
   if k not in used and not (typ=='exemplar' and a.get('Id')=='rId458'):rel.remove(a)
   else:files.add('word/'+a.get('Target'))
  rt=et.fromstring(z.read('_rels/.rels'))
  for a in list(rt):
   if not a.get('Type').endswith('officeDocument'): rt.remove(a)
  types=et.fromstring(z.read('[Content_Types].xml'))
  for a in list(types):
   if a.get('PartName') and a.get('PartName')[1:] not in files|{'word/document.xml'}:types.remove(a)
  with ZipFile(here/(typ+'.docx'),'w',ZIP_DEFLATED) as out:
   for f in sorted(files):
    item=z.read(f)
    if f=='word/settings.xml':
     t=et.fromstring(item)
     for node in list(t):
      if et.QName(node).localname in ['attachedTemplate','mailMerge','trackRevisions','docVars','documentProtection','writeProtection','rsids']:t.remove(node)
     item=xml(t)
    out.writestr(f,item)
   for f,r in [('_rels/.rels',rt),('word/document.xml',d),('word/_rels/document.xml.rels',rel),('[Content_Types].xml',types)]:out.writestr(f,xml(r))
 print('kept',files)

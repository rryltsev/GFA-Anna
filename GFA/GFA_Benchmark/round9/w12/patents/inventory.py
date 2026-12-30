"""Inventory published patent pages that predate W12. Build bibliographic candidate links."""
from light_tools import *
patent_re=re.compile(r'<dd itemprop="publicationNumber">([A-Z]{2,4}\d+[A-Z]?\d?)</dd>')
def paths():
 for top in ['expansion','round3','round4','round5','round6','round7','round8','round9']:
  for x in sorted((base/top).glob('**/*.html')):
   parts=x.relative_to(base).parts
   if top=='round9' and parts[1].startswith('w') and len(parts[1])>2 and parts[1][1:3].isdigit() and int(parts[1][1:3])>=12:continue
   yield x
def body(s):
 return s.partition('<section itemprop="description"')[2].partition('<section itemprop="claims"')[0].partition('<section itemprop="family"')[0]
def prop(s,key):
 a=re.search(r'itemprop="'+key+r'">(.*?)</',s,re.S)
 return strip(a[1])if a else ''
def desc(art):return body(text(base/art['path']))
def scan():
 old=rows('../../w11/noble/minima.csv')
 oldf={r['path']for r in old}
 oldids={r['pub']for r in old}
 oldfam={r['family']for r in old}
 sources=defaultdict(list)
 for x in paths():
  with x.open('rb')as fp:h=fp.read(71000).decode('utf-8','replace')
  mat=patent_re.search(h)
  if not mat:continue
  sources[mat[1]].append(x)
 output=[];repl=[]
 for n,fs in sorted(sources.items()):
  versions=[]
  for fn in fs:
   blob=fn.read_bytes();s=blob.decode('utf8','replace')
   t=body(s);lang=re.search(r'lang="([^\s"]+)"',t)
   title=strip(s.partition('<title>')[2].partition('</title>')[0]).split(' - ',1)[-1].rsplit(' - Google',1)[0]
   fam=re.search('<h2>ID=([0-9]+)</h2>',s)
   path=fn.relative_to(base).as_posix()
   urls1=sorted(set(re.findall(r'https://patentimages[^" <>]*?\.pdf',s)))
   versions.append([n,fam[1]if fam else'',path,hashlib.sha256(blob).hexdigest(),len(t),int(path in oldf),int(n in oldids),lang[1]if lang else'',t.count('google-src-text'),len(re.findall(r'<tr\b',t)),title,urls1[0]if urls1 else''])
  output.extend(versions)
  for rec in sorted(versions,key=lambda v:(-v[4],v[2])):
   # All versions have potential value. Keep the longest published text per language for the name index.
   if not any(a[0]==n and a[7]==rec[7] for a in repl):repl.append(rec)
 head='publication,family,path,sha256,body_chars,w11_file,w11_pub,language,translation_pairs,table_rows,title,pdf'
 write('registry.csv',head,repl)
 write('all_local.csv',head,output)
 print(len(output),'HTML;',len(repl),'longest per publication/lang;',len(sources),'publications;',len(set(v[1]for v in repl if v[1])),'known families;',len(sources.keys()-oldids),'different raw keys from w11')
 before={v['pub']:v['family']for v in rows('../../w08/cross/aliases.csv')}
 alt=defaultdict(set);links=defaultdict(list)
 for n,fam,path,*_ in repl:
  t=text(base/path)
  for kind,part in re.findall('<tr itemprop="([a-zA-Z]+)"[^>]*>(.*?)</tr>',t,re.S):
   if kind not in ('docdbFamily','pubs','applications','countryStatus','parentApps','childApps','forwardReferencesFamily','backwardReferencesFamily','forwardReferencesOrig','backwardReferencesOrig','similarDocuments'):continue
   ref=prop(part,'publicationNumber')
   if not ref:continue
   if kind in ('docdbFamily','pubs','applications','countryStatus'):
    if fam:alt[ref].add(fam)
    continue
   title=prop(part,'title');date=prop(part,'publicationDate');assignee=prop(part,'assigneeOriginal')
   links[ref].append((n,fam,kind,title,date,assignee))
 def combine(title):
  return Counter(r for r in title if r).most_common(1)[0][0]if any(title)else''
 def anchor(lst):return '|'.join(sorted(set(lst)-{''}))
 cache=set()
 for p in [*base.glob('round[3-9]/**/*.pdf'),*base.glob('expansion/**/*.pdf')]:
  if p.relative_to(base).as_posix().startswith('round9/w12'):continue
  cache.update(re.findall('[A-Z]{2}[0-9]{5,}[A-Z][0-9]?',p.name))
 idx=[]
 for ref,vals in links.items():
  title=combine([r[3]for r in vals])
  if not title:continue
  fam=anchor(alt[ref]) or before.get(ref,'')
  tags=[k for k,e in [
    ('ternary',r'\bternary\b|ternaire|ternär|tres componentes|three.{0,3}component|three.{0,3}element|三元|3元|3원계|삼원계'),
    ('rod',r'castability|rods?\b|bar[s ]|form(?:ing|ation) (?:ability|capability)|diameter|producing bulk|bulk.{0,15}(?:formabil|forming)|size|large[- ]dimension|high.?glass|棒|形成能|直径|大尺寸|大块|铸造'),
    ('bmg',r'\b(?:bulk|solid|massiv\w{0,2}|block|multicomponent|大块|块体|塊状|バルク|벌크)\b|块体|金属玻璃|バルク|벌크|alloy glass|metallic (?:glasses|glass)'),
    ('less',r'low.{0,5}(?:cost|dens)|simple|binary\b|noble|biodeg|biocompa|jewell?|alkaline[ -]?earth|Mg|Mg-|zinc|manganese|intermetallic|noble|低成本|高强|簡単|简[单易]|轻质'),
    ('other',r'electroplating|film|crystalline alloy powder|coating|nano.?composite|wire|ribbon|electrode|braz|solder|batter|plating|electroform|thin foil|powder|粉末|薄膜|涂层|箔材|镀层|带材|合金带|带的|聚合物|催化')
   ]if re.search(e,title,re.I)]
  idx.append([ref,fam,int(ref in sources),int(ref in cache),len(set(r[1]for r in vals)),len(vals),anchor(tags),title,combine([r[4]for r in vals]),combine([r[5]for r in vals]),anchor([r[0]for r in vals])])
 write('related.csv','publication,alias_family,local_html,local_pdf_by_name,citation_families,occurrences,tags,title,date,applicant,found_from',sorted(idx,key=lambda r:(-r[4],r[0])))
 print(len(idx),'linked publications;',sum(not r[1]and not r[2] and not r[3]for r in idx),'not previously indexed through this route')
if __name__=='__main__':scan()

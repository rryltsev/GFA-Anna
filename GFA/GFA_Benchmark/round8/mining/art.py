from catalog import *
links={'Xia06.pdf':'https://pubs.aip.org/aip/apl/article-pdf/doi/10.1063/1.2183367/13244858/101907_1_online.pdf',
 'wang.json':'https://api.crossref.org/works/10.1016/j.scriptamat.2010.01.023',
 'wu15.html':'https://www.mdpi.com/2075-4701/5/4/2134',
 'wu15.xml':'https://www.mdpi.com/2075-4701/5/4/2134/xml',
 'wu15.pdf':'https://mdpi-res.com/d_attachment/metals/metals-05-02134/article_deploy/metals-05-02134.pdf',
 'wu15c.json':'https://api.crossref.org/works/10.3390/met5042134'}
def get(pair):
 name,url=pair
 dest=p/name
 r=dict(name=name,url=url)
 try:
  if not dest.exists():
   with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 Chrome/131.0.0.0 Safari/537.36'}),timeout=20) as f:a=f.read()
   if name.endswith('.pdf') and not a.startswith(b'%PDF'):raise ValueError('not pdf')
   if name.endswith('.jpg') and not a.startswith(b'\xff\xd8'):raise ValueError('not jpg')
   dest.write_bytes(a)
  r['size']=dest.stat().st_size
 except Exception as e:r['error']=str(e)
 return r
def figs(nn,pii,n):
 return {f'{nn}_{i}.jpg':f'https://ars.els-cdn.com/content/image/1-s2.0-{pii}-gr{i}.jpg' for i in range(1,n+1)}
if __name__=='__main__':
 if '--fetch' in sys.argv:
  with ThreadPoolExecutor(3) as ex:
   results=list(ex.map(get,links.items()))
   if (p/'wang.json').exists():
    a=json.loads((p/'wang.json').read_text(encoding='utf8'))['message']
    print(a['title'],a.get('alternative-id'))
    results+=list(ex.map(get,figs('wang',a['alternative-id'][0],4).items()))
   results+=list(ex.map(get,figs('wu16','S0925838815319782',6).items()))
   (p/'article_log.json').write_text(json.dumps(results,indent=1),encoding='utf8')
   print([(r['name'],r.get('size',r.get('error'))) for r in results])


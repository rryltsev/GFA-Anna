from round9.catalog import fetch as net
from round9.w04.pt.network import D,load,write,clean
from urllib.parse import quote
from pathlib import Path
import sys,re,time
net.folder=D
url='https://patents.justia.com/patents-by-us-classification/148/403'
def get(start,end):
 for i in range(start,end+1):
  addr=url+('/page/'+str(i) if i>1 else '')
  p=net.fetch(('u%d.htmlx'%i,addr))
  if not p or 'Patent number:' not in load(p)and 'Patent number' not in load(p):break
  time.sleep(.8)
def lookup():
 for x in ('10.1006/jssc.2001.9138','10.1016/j.actamat.2018.07.039'):
  net.fetch((x.rsplit('.',1)[-1]+'.json','https://api.crossref.org/works/'+x))
def mg():
 doi='10.1016/S0966-9795(02)00189-9'
 net.parallel([('kraft.json','https://api.crossref.org/works/'+doi),
               ('kraft_oa.json','https://api.openalex.org/works/https://doi.org/'+doi),
               ('dcw.pdf','https://archiv.ub.uni-marburg.de/diss/z2001/0398/pdf/dcw.pdf')])
if __name__=='__main__':
 if sys.argv[1]=='dc':net.fetch(('dcw.pdf','https://open.uni-marburg.de/bitstreams/056cb92d-f300-4cf4-b667-4f1240546f21/download'))
 if sys.argv[1]=='gi':net.fetch(('gi24.pdf','https://jmmab.com/download/2024/1/1450-53392400009G.pdf'))
 if sys.argv[1]=='mg':mg()
 if sys.argv[1]=='justia':get(int(sys.argv[2]),int(sys.argv[3]))
 if sys.argv[1]=='ref':lookup()

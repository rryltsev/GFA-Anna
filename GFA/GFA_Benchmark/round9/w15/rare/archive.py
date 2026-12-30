"""List openly linked publications in EX4's public directory. No remote requests."""
from papers import *
from urllib.parse import urljoin
host='https://mmp.iphy.ac.cn/'
def listed(n):
 t=text(n)
 links=re.findall(r"""<a\s+href=["']([^"']*)["']\s+class=["']STYLE1["'][^>]*>(.*?)</a>(.*?)(?=</tr>)""",t,re.S|re.I)
 for detail,name,trail in links:
  k=re.search("""href=["']([^'"]+)""",trail)
  title=strip(name)
  if title and title[0]=='\ufeff':title=title[1:]
  yield [n,urljoin(host,detail)if detail else '',title,urljoin(host,k.group(1)) if k else '']
def records():
 cn=[b for p in ['iphylist.html']+[f'iphy_{i:02}.html' for i in range(2,46)]for b in listed(p)]
 yrs=list(listed('iphy08.html'))+list(listed('iphyw08.html'))
 return cn,yrs
if __name__=='__main__':
 cn,yrs=records()
 print(len(cn),len(set(r[1]for r in cn)),len(yrs))
 write('EX4.csv','file,detail,title,public_link',cn+yrs)

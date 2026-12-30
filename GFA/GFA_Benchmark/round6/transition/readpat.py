from pathlib import Path
import re,html,sys,json
def clear(s):
    return ' '.join(html.unescape(re.sub(r'<[^>]*>','',s)).split())
def readpat(f):
    s=f.read_text('utf-8')
    z=re.findall(r'<section itemprop="description".*?</section>',s,re.S)
    raw=z[-1] if z else s
    patentid=f.stem
    t=clear(raw)
    tables=[clear(i) for i in re.findall(r'<table.*?</table>',raw,re.S)]
    tags=re.findall(r'https://patentimages[^"]+\.pdf',s)
    return dict(link=tags[0] if tags else None,text=t,tables=tables,title=clear(re.search('<title>(.+?)</title>',s,re.S)[1]))
if __name__=='__main__':
    for f in (list(Path('.').glob('*.html')) if len(sys.argv)==1 else [Path(k+'.html') for k in sys.argv[1:]]):
        if f.exists():
            d=readpat(f);t=d['text'];print(d['title'],len(t),len(d['tables']),d['link'])
            print([i[:115] for i in d['tables'][:2]])
            print([x[0] for x in re.finditer(r'.{0,22}(?:临界直径|尺寸|临界尺寸|最大直径|mm|实施例[123]).{0,45}',t,re.I)][-6:])

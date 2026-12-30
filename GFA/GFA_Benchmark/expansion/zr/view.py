from pathlib import Path
import fitz,re,sys
for path in Path().glob('*.pdf'):
    if path.read_bytes()[:4]!=b'%PDF': continue
    f=fitz.open(path)
    if len(sys.argv)>1 and path.stem==sys.argv[1]:
        for p in map(int,sys.argv[2:]):
            f[p-1].get_pixmap(matrix=fitz.Matrix(1.8,1.8),alpha=False).save(path.stem+str(p)+'.png')
    if len(sys.argv)>1:continue
    print('\n',path.name,len(f))
    for p in f:
        t=p.get_text()
        Path(path.stem+'_'+str(p.number+1)+'.txt').write_text(t,encoding='utf8')
        z=re.findall(r'.{0,60}(?:diameter|maximum size|critical size|critical casting|\bDmax|castable|[0-9] mm|maximum thickness).{0,65}',re.sub(r'\s+',' ',t),flags=re.I)
        if z:print(p.number+1,'; '.join(z[:4]))

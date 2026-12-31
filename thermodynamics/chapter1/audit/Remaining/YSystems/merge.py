"""Merge the three binary SGTE descriptions used in each Y extrapolation.
Optional reproducibility tool. Input: path to the 12 CC BY 4.0 binary TDBs.
"""
from pathlib import Path
import csv,re,hashlib,sys
BASE=Path(__file__).resolve().parent
OUT=BASE/'input'
main={'Y-Al-Ga':['AlGa-00Mat','AlY-18Hu','GaY-13Idb'],
      'Y-Ga-Ge':['GaGe-79Ans-LB','GaY-13Idb','GeY-13Idb']}
names=('AlGa-00Mat AlGa-78Ans AlGa-92Wat-LB AlY-06AlS AlY-06Liu AlY-15Hua '
       'AlY-18Hu AlY-95Gro-LB AlY-98Luk GaGe-79Ans-LB GaY-13Idb GeY-13Idb').split()
def csvfile(file,data):
    with (OUT/file).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)

def load(directory):
    src=[]; params=[];db={}
    for name in names:
        filename=name+'.tdb'
        raw=(directory/filename).read_bytes()
        lines=raw.decode('latin1').splitlines()
        ref=' '.join(r[1:].strip() for r in lines[3:6] if r.startswith('$ ') and 'created' not in r)
        data='\n'.join('' if s.strip().startswith('$') else s.split('$')[0] for s in lines)
        commands=[' '.join(i.split()) for i in data.split('!') if i.strip()]
        db[name]=commands
        matches=list(re.finditer(r'(?i)PAR\s+L\(LIQUID,([A-Z]+),([A-Z]+);(\d+)\),,\s*([^;]+);',data))
        assert matches
        for j,m in enumerate(matches):
            line=data.count('\n',0,m.start())+1
            i,k,order,expr=m.groups();assert j==int(order)
            expr=''.join(expr.split())
            pat=r'([+-]?[0-9.]+)(?:([+-][0-9.]+)\*T)?(?:([+-][0-9.]+)\*T\*\*2)?'
            co=re.fullmatch(pat,expr);assert co,(name,expr)
            a,b,c=(float(v or 0) for v in co.groups())
            params.append(dict(model=name,first=i.title(),second=k.title(),order=j,A=a,B=b,C=c,line=line,expression=expr))
        src.append(dict(model=name,role='primary' if any(name in v for v in main.values()) else 'alternative',
                        source=ref,license='CC BY 4.0',url='https://orchid-project.org/data/databases/sgte-binary/'+filename,
                        sha256=hashlib.sha256(raw).hexdigest()))
    csvfile('parameters.csv',params);csvfile('sources.csv',src)
    return db

def assemble(system,db):
    # Binary intermetallics with different phase names remain separate.
    # %A/%B refer only to magnetic models. No TC/BMAG terms occur in these inputs.
    meta={}; ph={}; const={}; par={}; fun={}
    def keep(d,k,v):
        assert d.setdefault(k,v)==v,(k,d[k],v)
    def trim(text):return re.sub(r' N(?: [A-Za-z0-9_-]+)?$',' N',text)
    def full(name):return name.split(':')[0]
    for n in main[system]:
        for cmd in db[n]:
            s=cmd.split()
            if s[0]=='ELEMENT':keep(meta,s[1],cmd.replace('ORTHORHOMBIC_GA','ORTHORHOMBIC_A11'))
            if s[0]=='FUNCTION' and s[1] not in ('R','ZERO','UN_ASS'):
                keep(fun,s[1],trim(cmd))
            if s[0]=='PHASE':keep(ph,full(s[1]),' '.join(['PHASE',full(s[1]),'%']+s[3:]))
            if s[0]=='CONST':
                subs=[a.replace('%','').replace(',',' ').split() for a in cmd.split(' ',2)[2].split(':')[1:-1]]
                k=full(s[1]);assert subs and len(subs)==int(ph[k].split()[3])
                if k not in const:const[k]=[set() for a in subs]
                for a,b in zip(const[k],subs):a.update(b)
            if s[0]=='PAR':
                v=cmd[4:].replace('),,',') 298.15 ').replace(';,,' ,'; 6000 ')
                h,v=v.split(')',1)
                assert h[0] in ('L','G'),cmd
                if ';' not in h:h+=';0'
                body=' '.join(trim(v.strip()).split())
                if '+UN_ASS' in body or '+ZERO' in body:continue
                keep(par,h+')',body)
    txt=['$ Binary extrapolation only. Derived from B. Hallstedt, SGTE collection, CC BY 4.0.',
         '$ ' + ' + '.join(main[system])+'. See sources.csv. No ternary adjustments.']
    txt += [s+' !' for s in meta.values()]
    txt+=['TYPE_DEFINITION % SEQ * !']
    txt += [s+' !' for s in fun.values()]
    for k in ph:
        txt+=[ph[k]+' !','CONSTITUENT '+k+' :'+':'.join(','.join(sorted(c))for c in const[k])+': !']
    txt+=['PARAMETER '+k+' '+body+' !' for k,body in par.items()]
    s='\n'.join(txt)+'\n'
    assert 'UN_ASS' not in s and 'ZERO' not in s
    (OUT/(system+'.tdb')).write_bytes(s.encode('ascii'))
    print(system,len(ph),len(par))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    db=load(Path(sys.argv[1]))
    for sid in main:assemble(sid,db)

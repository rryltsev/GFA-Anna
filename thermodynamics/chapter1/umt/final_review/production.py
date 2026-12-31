"""Portable check of the 18 full pilot time series. Standard library, no cluster access."""
from pathlib import Path
import csv,gzip,io,hashlib,json,statistics,sys
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'production'
SRC=ROOT.parent/'completed'/'21570264'/'results'
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    build='--export' in sys.argv
    if build:OUT.mkdir(exist_ok=True)
    model=json.loads((ROOT.parent/'protocol.json').read_text())
    assert model['T_K']==1566 and model['p0_bar']==1.01325
    means={}
    for entry in read(ROOT.parents[1]/'UMT_pilot_CuNiZr_1566K.csv'):
        state=entry['id']
        target=OUT/(state+'.csv.gz')
        if build:
            lines=[]
            for rep in (1,2,3):
                folder=SRC/state/f'r{rep}'
                f=folder/'thermo.csv'
                done=json.loads((folder/'done.json').read_text())
                meta=json.loads((folder/'meta.json').read_text())
                assert done['status']=='completed' and done['step']==80000
                assert hashlib.sha256(f.read_bytes()).hexdigest()==done['hashes']['thermo.csv']
                assert meta['model_sha256']==model['model_sha256'] and meta['replica']==rep
                assert meta['state_id']==state and meta['counts']=={el:int(entry['N_'+el]) for el in ('Cu','Ni','Zr')}
                lines.extend(dict(replica=rep,**r) for r in read(f) if r['stage']=='production')
            csvout=io.StringIO(newline='')
            w=csv.DictWriter(csvout,fieldnames=lines[0],lineterminator='\n')
            w.writeheader()
            w.writerows(lines)
            target.write_bytes(gzip.compress(csvout.getvalue().encode(),mtime=0))
        with gzip.open(target,'rt',encoding='utf8') as fh:rows=list(csv.DictReader(fh))
        assert len(rows)==9000
        hh=[]
        for rep in (1,2,3):
            sub=[r for r in rows if int(r['replica'])==rep]
            assert [int(r['step']) for r in sub]==list(range(50010,80001,10))
            hh.append(statistics.fmean(((float(r['Epot_eV'])+float(r['Ekin_eV']))*96.48533212331002+
                           float(r['V_A3'])*1.01325*6.02214076e-5)/800 for r in sub))
        means[state]=statistics.fmean(hh)
    assert len(means)==6
    for r in read(ROOT/'chapter.csv'):
        h=means[r['id']]-sum(means['REF-'+el+'-1566']*int(r['N_'+el])/800 for el in ('Cu','Ni','Zr'))
        assert abs(h-float(r['GRACE']))<1e-8
        print(r['id'],format(h,'.10f'))
if __name__=='__main__':main()

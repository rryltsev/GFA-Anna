"""Сверка чисел атомов в локальных траекториях ASE. Файлы траекторий открываются только для чтения."""
from pathlib import Path
import argparse,csv
from collections import Counter,defaultdict
def check(reader,path,row):
 counts=[]
 for atoms in reader(str(path),index=':',format='traj'):
  counts.append(Counter(atoms.get_chemical_symbols()))
 if not counts:return dict(result='empty')
 elements=row['system'].split('-');expected=[int(row['n'+str(i)])for i in (1,2,3)]
 actual=[counts[0][e]for e in elements];N=sum(counts[0].values())
 good=N>0 and sum(actual)==N and all(n*800==x*N for n,x in zip(actual,expected))
 outcome=('varying_counts' if any(t!=counts[0] for t in counts[1:]) else 'wrong_fractions' if not good else 'same_fractions_different_size' if N!=800 else 'match_800')
 return dict(result=outcome,frames=len(counts),frames_match=int(row['frames'])==len(counts),N=N,first_N1=actual[0],first_N2=actual[1],first_N3=actual[2])
def main():
 from ase.io import iread
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('directory',type=Path);ap.add_argument('--out',type=Path,default=Path('trajectory_audit.csv'))
 args=ap.parse_args()
 if not args.directory.is_dir():ap.error('Каталог не найден')
 if args.out.exists():ap.error('Файл результата уже существует. Укажите другое имя в --out.')
 base=Path(__file__).resolve().parent/'tables'
 with (base/'old_GRACE_214.csv').open(encoding='utf-8-sig')as fp:rows=list(csv.DictReader(fp))
 with (base/'MD_archive_98.csv').open(encoding='utf-8-sig')as fp:matched={u['near']:u['id']for u in csv.DictReader(fp)}
 found=defaultdict(list)
 for p in args.directory.rglob('*.traj'):
  if p.is_file():found[p.name].append(p)
 report=[]
 for t in rows:
  files=found[t['traj']];v={k:t[k] for k in ['row','system','T_file','traj','n1','n2','n3']}
  v.update(reuse_id=matched.get(t['row'],''),nfiles=len(files))
  if len(files)!=1:v.update(result='ambiguous_path' if files else 'missing')
  else:
   try:v.update(check(iread,files[0],t))
   except Exception as exc:v.update(result='read_error',error=type(exc).__name__)
  report.append(v)
 with args.out.open('x',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for v in report for k in v)));w.writeheader();w.writerows(report)
 print(Counter(u['result']for u in report))
if __name__=='__main__':main()

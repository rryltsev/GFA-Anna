"""Экспорт вспомогательной базы для pycalphad и контроль после чтения."""
from points import *
def export():
 db=build()
 fname=root/'AlNiZr_binary_A.tdb'
 db.to_file(str(fname),fmt='tdb',if_exists='overwrite',if_incompatible='ignore')
 body=fname.read_text()
 body=body.replace(str(Path.home()),'<home>')
 fname.write_text('$ Al-Ni-Zr. BINARY EXTRAPOLATION ONLY. NO ASSESSED TERNARY COMPOUNDS.\n$ Re-export for pycalphad, not a validated commercial database.\n$ SGTE binaries by Bengt Hallstedt (ORCHID), CC BY 4.0. See SOURCES.md.\n$ Merged and written with pycalphad. Input files unchanged in tdb/.\n'+body)
 db2=Database(str(fname))
 assert set(db.phases)==set(db2.phases)
 w=makews(db2,1200)
 refs={r['code']:r for r in csv.DictReader(open(root/'results/eq_A.csv',encoding='utf-8-sig'))if r['mode']=='nom' and r['T']=='1565'}
 res=[]
 for r in readinputs():
  a=single(w,vec(r));b=refs[r['code']]
  res.append(dict(code=r['code'],phases=a['phases'],phases_identical=int(a['phases']==b['phases']),abs_dG=abs(a['GM']-float(b['GM'])),abs_dL=abs(a['liquid']-float(b['liquid']))))
 print('TDB',len(db.phases),len(db2.phases),len(res),sum(t['phases_identical'] for t in res),max(t['abs_dG']for t in res),max(t['abs_dL']for t in res))
 assert all(t['phases_identical'] and t['abs_dG']<1.e-3 and t['abs_dL']<1.e-5 for t in res)
 save('reimport.csv',res)
if __name__=='__main__':export()

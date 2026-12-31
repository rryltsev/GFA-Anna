"""Optional. Recreate the reduced local inputs from the adjacent audits."""
from pathlib import Path
import hashlib,csv,shutil,json
root=Path(__file__).resolve().parent
inp=root/'input'
sources={
 'models29.csv':'../../umt/series26/final/models29.csv',
 'archive157.csv':'../BinaryComparison/results/archive157.csv',
 'revised94.csv':'../BinaryComparison/results/revised94.csv',
 'nominal297.csv':'../Miedema/results/comparison297.csv',
 'archive427.csv':'../Miedema/results/ternary427.csv',
 'pilot.csv':'../../umt/final_review/chapter.csv',
 'elements.csv':'../Miedema/input/elements.csv',
 'liquid.py':'../Miedema/liquid.py',
 'AN_parameters.csv':'../AlNiZr/input/liquid.csv',
 'CN119.csv':'../CuNiZr/input/CuNiZr_119.csv',
 'AN91.csv':'../Deffrennes/AlNiZr_91.csv',
 'AC_steps.csv':'../AlCuZr/input/steps.csv'
}
def digest(f):return hashlib.sha256(f.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
def subset(path,keys):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return [{k:r[k] for k in keys} for r in csv.DictReader(f)]
meta={}
for name,path in sources.items():
    original=root/path
    target=inp/name if name!='liquid.py' else root/name
    keys=None
    if name=='archive427.csv':keys=['idx','system','form','M_liq','H_GRACE_archive','H_exp_archive','unverified_pairs']
    if name in ('AN91.csv','CN119.csv','AC_steps.csv'):
        keys=['code','T_K']+['N_'+k for k in {'AN91.csv':('Al','Ni','Zr'),'CN119.csv':('Cu','Ni','Zr'),'AC_steps.csv':('Al','Cu','Zr')}[name]]
        if name=='AN91.csv':keys+=['matching_row']
        if name=='CN119.csv':keys+=['id_A','archive_T','archive_Cu','archive_Ni','archive_Zr']
    if keys:
        out=subset(original,keys)
        with target.open('w',encoding='utf8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=keys,lineterminator='\n')
            w.writeheader();w.writerows(out)
    else:
        target.write_bytes(original.read_bytes().replace(b'\r\n',b'\n'))
    meta[name]=dict(source=path,original_sha256_LF=digest(original),columns=keys)
(inp/'local.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf8',newline='\n')
files=sorted(inp.glob('*'))+[root/'liquid.py']
(root/'inputs.sha256').write_text(''.join(f'{digest(f)}  {f.relative_to(root).as_posix()}\n' for f in files),
                                  encoding='utf8',newline='\n')

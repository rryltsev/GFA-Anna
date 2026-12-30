"""Run locally in round4/transition with python -B compile.py. Stdlib only."""
from pathlib import Path
import csv, json, re, hashlib, io
from itertools import combinations
base=Path(__file__).resolve().parent
def rows(file):
    with (base/file).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t" if str(file).endswith('.tsv') else ','))
def load(file):
    return json.loads((base/file).read_text(encoding="utf-8-sig"))
def digest(file):
    return hashlib.sha256((base/file).read_bytes()).hexdigest()
a=rows("wang_first.csv")
b=rows("../early/Wang_reader2.csv")
assert a==b and len(a)==6
old=rows("../../expansion/iron/support.tsv")
sec={i["formula"]:float(i["Dmm"]) for i in old if i["doi"]=="10.1557/jmr.2011.187"}
assert sec=={i["formula"]:float(i["Dmm"]) for i in a}
assert all(int(i['Tx'])-int(i['Tg'])==int(i['dTx']) for i in a)
assert all(i['formula']==f'Co{65-x}Ta{x}B35' for x,i in enumerate(a,start=5))
assert 'critical diameters up to 2 mm' in (base/'WangArticle').read_text(encoding='utf-8')
assert 'copper mold casting' in (base/'WangArticle').read_text(encoding='utf-8')
assert digest("Wang_tab1.jpg")=='08da6d5613f5fc86dffa847088dbcbc5ec62872e37aec85f4d405422c8740717'
assert load("CoTaB.cross.json")["message"]["page"]=="2072-2079"
registration=load("../../registration.json")
exclusions={"excluded":registration['excluded'],"landolt":registration['landolt_previously_screened'],
            "old_RF":load("../../round3/design.json")['prior_RF_ternaries'],"studied":load("../../round3/locked.json")['systems']}
out=[]
for i,rec in enumerate(a,start=2):
    sys='-'.join(sorted(re.findall('[A-Z][a-z]?',rec['formula'])))
    assert all(sys not in d for d in exclusions.values())
    out.append(['Wang11','Wang_tab1.jpg','10.1557/jmr.2011.187','2072-2079',f'T1.row{i}.dc',
        'Cu_mould_rod_dc_XRD_not_verified',rec['formula'],rec['Dmm'],rec['Tg'],rec['Tx'],rec['Tl'],'K'])
p=base/'primary.tsv'
with io.StringIO(newline='') as file:
    writer=csv.writer(file,delimiter='\t',lineterminator='\n')
    writer.writerow(rows('../../round3/transition/primary.tsv')[0].keys())
    writer.writerows(out)
    if (base.parent/'locked.json').exists():
        assert file.getvalue().encode('utf-8')==p.read_bytes()
    else:
        p.write_bytes(file.getvalue().encode('utf-8'))
summary={"system":sys,"ternary":len(a),"all_same":a==b,"equal_old_secondary":len(sec),
         "overlaps":{k:sys in d for k,d in exclusions.items()},
         "comparable_pairs":sum(i['Dmm']!=j['Dmm'] for i,j in combinations(a,2)),
         "hashes":{file:digest(file) for file in ['WangArticle','Wang_tab1.jpg','Wang_tab2.jpg',
         'Wang_figAb.jpg','wang_first.csv','../early/Wang_reader2.csv','../../expansion/iron/support.tsv','primary.tsv']}}
assert summary["comparable_pairs"]==11
(base/'checks.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps(summary,ensure_ascii=False,indent=2))

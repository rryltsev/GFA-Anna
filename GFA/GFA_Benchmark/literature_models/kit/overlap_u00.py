"""Recheck SI1 and SI3 trainInd, with no MATLAB code execution.
Use the original spreadsheet and original CBNN_Dmax.mat. Needs openpyxl and scipy.
"""
import argparse,hashlib,re
from collections import defaultdict
from decimal import Decimal as D
from pathlib import Path
from score import ROOT,read,write
def parse(t):
    t=t.strip()
    tok=re.findall(r'(?:[A-Z][a-z]?|\([A-Za-z0-9.]+\))[0-9.]+',t)
    if not tok or ''.join(tok)!=t: raise ValueError(t)
    amounts=defaultdict(D)
    for item in tok:
        name,n=re.fullmatch(r'([A-Z][a-z]?|\([A-Za-z0-9.]+\))([0-9.]+)',item).groups()
        if name.startswith('('):
            vals=parse(name[1:-1])
            for e,f in vals.items():amounts[e]+=f*D(n)/sum(vals.values())
        else:amounts[name]+=D(n)
    return {k:v for k,v in amounts.items() if v>0}
def key(t):
    m=parse(t)
    return tuple((e,(100*f/sum(m.values())).quantize(D('0.0000000001'))) for e,f in sorted(m.items()))

def main():
    from scipy.io import loadmat
    from openpyxl import load_workbook
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('xlsx',type=Path)
    p.add_argument('mat',type=Path)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    for file,sha in [(args.xlsx,'d301232c35ee309b841bd68265d68f786c1ea53a0526b3b87c52ce1eba22a2fb'),(args.mat,'ac23b31120cf884fffe5c9dbeb78f6193a395d417fffd08a53f6e2d2f5960319')]:
        if hashlib.sha256(file.read_bytes()).hexdigest()!=sha:raise ValueError('Version mismatch, re-audit separately')
    data=load_workbook(args.xlsx,data_only=True,read_only=True)['Sheet1'].values
    headers=list(next(data))
    rows={}
    nums=[]
    for j,v in enumerate(data,2):
        rows[j]=key(v[headers.index('composition')])
        try:float(v[headers.index('D_max')])
        except (TypeError,ValueError):continue
        nums.append(j)
    tr=loadmat(args.mat,simplify_cells=True,variable_names=['tr_Dmax'])['tr_Dmax']
    train={nums[int(i)-1] for i in tr['trainInd']}
    if (len(rows),len(nums),len(train))!=(7949,7604,7300):raise ValueError('SI counts changed')
    target=defaultdict(set)
    for r in read(ROOT/'data/r9_report.csv'):target[r['system']].add(key(r['formula_at']))
    results=[]
    for sys,k in sorted(target.items()):
        sup={j for j,z in rows.items() if set(sys.split('-'))<=set(dict(z))}
        exact={j for j in sup if rows[j] in k}
        results.append(dict(system=sys,n_R9=len(k),n_SI1_superset=len(sup),n_SI1_exact=len(exact),
             distinct_R9_match=len({rows[j] for j in exact}),n_Dtrain_superset=len(train&sup),
             n_Dtrain_exact=len(train&exact),excel_rows_SI1_exact=','.join(map(str,sorted(exact))),
             excel_rows_Dtrain_superset=','.join(map(str,sorted(train&sup)))))
    write(args.output,results)
    if read(args.output)!=read(ROOT/'checks/U00_overlap.csv'):raise ValueError('Unexpected matches')
    print('Matched SI1 and trainInd checks')
if __name__=='__main__':main()

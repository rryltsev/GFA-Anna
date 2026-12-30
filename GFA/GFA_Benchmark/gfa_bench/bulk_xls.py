"""Additional audit only, xlrd==2.0.2. Does not modify the frozen corpus."""
from collections import Counter
import csv,json
from pathlib import Path
import xlrd
P=Path('raw/bulk')
def norm(v):
    if str(v).strip()=='':return None
    try:return round(float(v),5)
    except ValueError:return str(v).strip()
def main():
    wb=xlrd.open_workbook(P/'D20_data.xls')
    sh=wb.sheet_by_index(0)
    xls=[tuple(map(norm,sh.row_values(i))) for i in range(1,sh.nrows) if sh.cell_value(i,0)]
    csvrows=list(csv.reader((P/'D20_data.csv').open(encoding='utf8')))
    rows=[tuple(map(norm,r)) for r in csvrows[1:]]
    # Cached XLS values in the class field are unreliable. Compare all other fields.
    cx=Counter((a,b,d,e,f) for a,b,c,d,e,f in xls)
    cc=Counter((a,b,d,e,f) for a,b,c,d,e,f in rows)
    dualX=Counter((x[0],x[1]) for x in xls)
    dualC=Counter((x[0],x[1]) for x in rows)
    summary={'xlrd':xlrd.__version__,'sheet':sh.name,'nrows':sh.nrows,'nonempty_xls':len(xls),
             'xls_code_counts':dict(Counter(c[2] for c in xls)),'csv_classes':dict(Counter(c[2] for c in rows)),
             'n_csv':len(rows),'same_formula_D':sum((dualX&dualC).values()),'same_except_class':sum((cx&cc).values()),
             'only_xls_first':list((cx-cc).elements())[:8],'only_csv_first':list((cc-cx).elements())[:8]}
    print(summary)
    Path('data/bulk_D20_check.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
if __name__=='__main__':main()

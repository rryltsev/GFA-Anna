"""Collect the scientific time series, retaining native resolution for each segment."""
import csv
import json
from pathlib import Path
from audit import STAGES
def export():
    out=Path('results/thermo')
    out.mkdir(exist_ok=True)
    systems=json.loads(Path('configs/pilot.json').read_text())['systems']
    for s in systems:
        dest=out/f'{s}.csv'
        tmp=dest.with_suffix('.csv.part')
        parent=Path('runs/screen')/s
        columns=None
        n=0
        with tmp.open('w',encoding='utf-8',newline='') as f:
            output=csv.writer(f,lineterminator='\n')
            for stage in STAGES:
                root=parent/stage
                st=json.loads((root/'stats.json').read_text())
                with (root/'thermo.csv').open(encoding='utf-8') as inp:
                    r=csv.reader(inp)
                    header=next(r)
                    if columns is None:
                        columns=header
                        output.writerow(['stage','mode',*header])
                    assert columns==header
                    values=list(r)
                    assert int(st['duration_ps']*1000)==(len(values)-1)*10
                    for i,record in enumerate(values):
                        assert float(record[1])==10*i and len(header)==len(record)
                        output.writerow([stage,st['mode'],*record])
                        n+=1
        tmp.replace(dest)
        print(s,n)
if __name__=='__main__': export()

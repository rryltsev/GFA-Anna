"""Make English reading copies of the focused blocks. The original JSONLs stay intact."""
from pathlib import Path
import json,csv

def blocks(x):
    return [json.loads(line) for line in (x/'blocks.jsonl').read_text(encoding='utf-8-sig').splitlines()]

def table(records):
    cols=list(records[0])
    def row(l):return '| '+' | '.join(str(k).replace('|',r'\|') for k in l)+' |'
    return [row(cols),row(['---']*len(cols)),*[row([r[k] for k in cols]) for r in records],'']

def main():
    R=Path(__file__).resolve().parent
    for d in (R/'magnesium',R/'cobalt'):
        title='González et al. (2009)' if d.name=='magnesium' else 'Lai et al. (2019, 2020) and Dun et al. (2012)'
        md=['# '+title,'','Selected evidence for critical casting diameters, thermal data and phase identification. '
             'Includes editorial notes. The page numbers refer to the supplied PDFs. '
             'The [manifest](manifest.json) identifies the originals.','','[Structured blocks](blocks.jsonl)','']
        if d.name=='cobalt':
            md+=['[Composition maps and checks](observations_checked.csv) · [Thermal data](thermal.csv) · [Phases](phases_checked.csv)','']
            with (d/'thermal.csv').open(encoding='utf-8-sig',newline='') as file:co=list(csv.DictReader(file))
        last=None
        for b in blocks(d):
            key=b.get('source','González 2009'),b['page']
            if last!=key:md+=['## '+key[0]+' · PDF p. '+str(key[1]),'']
            last=key
            md+=['<!-- '+b['id']+' -->']
            if b['content']:md+=[b['content'],'']
            if 'asset' in b:
                assert (d/b['asset']).is_file()
                md+=['!['+b['id']+']('+b['asset']+')','']
            if 'measurements' in b:md+=['[Measurements]('+b['measurements']+')','']
            if 'composition_mass_percent' in b:md+=table([b['composition_mass_percent']])
            if 'records' in b:
                md+=['[Data and derived fields]('+b['table_file']+')','']+table(b['records'])
            if d.name=='cobalt' and b['type']=='table':
                rows=[r for r in co if r['pdf']==key[0]+'.pdf' and b['content'].startswith(r['locator'])]
                assert rows
                md+=table([{k:v for k,v in r.items() if k not in ('pdf','page','locator')} for r in rows])
            if b.get('notes'):md+=[b['notes'],'']
        (d/'document.md').write_text('\n'.join(md),encoding='utf-8')
    orig=(R.parent/'literature_request/DOI_Dmax_H15.txt').read_text(encoding='utf-8-sig').strip().splitlines()
    got={q['doi'] for q in json.loads((R/'sources/source.json').read_text(encoding='utf-8')).values()}
    assert set(orig[:6])==got and len(set(orig))==len(orig)
    (R/'DOI_remaining.txt').write_text('\n'.join(orig[6:])+'\n',encoding='utf-8')
    print(len(orig),len(got),len(orig)-len(got))
if __name__=='__main__':main()

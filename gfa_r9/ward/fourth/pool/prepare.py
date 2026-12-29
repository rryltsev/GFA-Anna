"""Build the external Ward classifier pool without reading benchmark outcomes."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import zipfile
from collections import defaultdict,Counter
from fractions import Fraction
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
WARD=HERE.parents[1]/'ward2018'
LANDOLT='10.1007/b58222'
PATTERN=re.compile(r'([A-Z][a-z]?|[\[\](){}])(\d+(?:\.\d*)?|\.\d+)?')
CLASSES={'BMG','Ribbon','None'}


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):
            h.update(block)
    return h.hexdigest()


def write(path,rows):
    payload=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n',float_format='%.17g').encode('utf-8-sig')
    if not path.exists() or path.read_bytes()!=payload:
        path.write_bytes(payload)


def parse(text):
    raw=text.replace(' ','')
    pos=0
    stack=[('',defaultdict(Fraction))]
    seen=[]
    while pos<len(raw):
        m=PATTERN.match(raw,pos)
        if not m: raise ValueError('bad syntax')
        pos=m.end()
        t,num=m.groups()
        x=Fraction(num or '1')
        if t in '[({':
            if num: raise ValueError('misplaced coefficient')
            stack.append((t,defaultdict(Fraction)))
        elif t in '])}':
            sym,g=stack.pop()
            if sym+t not in ['[]','{}','()'] or not g: raise ValueError('unbalanced')
            for el,v in g.items(): stack[-1][1][el]+=v*x
        else:
            seen.append(t)
            stack[-1][1][t]+=x
    if len(stack)!=1: raise ValueError('unclosed')
    el=stack[0][1]
    total=sum(el.values())
    if not total: raise ValueError('empty formula')
    names=sorted(e for e in el if el[e]>0)
    key='|'.join(['-'.join(names)]+[str(el[e]/total) for e in names])
    flat=''.join(e+format(float(el[e]),'.14g') for e in names)
    return key,flat,set(names),total,len(seen)!=len(names)


def norm(s):
    return re.sub(r'^https?://(?:dx\.)?doi.org/','',unquote(str(s)).lower().strip())


def protected(base,aliases):
    data={}
    cfg=json.loads((base/'config.json').read_text(encoding='utf-8-sig'))
    aliases=list(aliases)+[{norm(k),norm(v)} for k,v in cfg.get('source_aliases',{}).items()]
    for filename in ['labels','training_blocked']:
        t=pd.read_csv(base/(filename+'.csv'),dtype=str,encoding='utf-8-sig',keep_default_na=False,
                      usecols=lambda v:v in {'obs_id','key','system','source_group','doi','originating_doi','corroboration','source'})
        assert t.obs_id.is_unique and t.key.ne('').all() and t.source_group.ne('').all()
        refs={norm(x) for col in ['source_group','doi','originating_doi','corroboration','source']
              if col in t for value in t[col] for x in re.split(r'[|;\s]+',value) if x}
        refs.update(norm(v)for v in cfg.get('exclude_sources',[]))
        while True:
            n=len(refs)
            for group in aliases:
                if group&refs: refs.update(group)
            if n==len(refs):break
        specs={s:frozenset(s.split('-')) for s in t.system.unique()}
        data[filename]=(specs,refs,dict(zip(t.key,t.obs_id)))
    return data


def catalogue():
    rules={}
    with (HERE/'metadata.csv').open(encoding='utf-8-sig') as f:
        metadata={r['doi']:r for r in csv.DictReader(f)}
    aliases=[{norm(k),norm(r['pii'])} for k,r in metadata.items()]
    aliases.append({LANDOLT,'10.1007/10510374_2','10.6084/m9.figshare.7230788','10.6084/m9.figshare.7230788.v1'})
    for row in csv.DictReader((HERE/'sources.csv').open(encoding='utf-8-sig')):
        if row['decision']=='experiment':
            m=metadata[row['source_group']]
            assert m['year']==row['year'] and row['code'] in (m['pii'],m['doi'])
        for i in range(int(row['from_id']),int(row['to_id'])+1):
            assert i not in rules
            rules[i]=row
    return rules,metadata,aliases


def main(base,out):
    archive=WARD/'Ward2018.zip'
    props=WARD/'embedded/elements.csv'
    book=HERE/'glass_ternary_landolt.json.gz'
    assert sha(archive)=='bcd1d73cc4c771340d0f730b13e413743a6ae129691bdc3fa2c48d7b04aa7299'
    assert sha(book)=='748efd0bd85da497ebcb894b2681bc7c16aed52295344432ca501216832aa260'
    with zipfile.ZipFile(archive) as z:
        ward=json.loads(z.read('Ward2018/data/datasets/citrine/training_data.json'))
        text=z.read('Ward2018/data/datasets/bmg.data').decode().splitlines()[1:]
    direct,metadata,aliases=catalogue()
    protected_sets=protected(base,aliases)
    assert len(ward)==len(text)==len(direct)==8415
    ref=json.loads(gzip.decompress(book.read_bytes()))
    assert ref['columns']==['formula','phase','processing','gfa'] and len(ref['data'])==7191
    history=defaultdict(list)
    for no,(formula,phase,method,gfa) in enumerate(ref['data'],1):
        assert int(phase=='AM')==gfa
        history[parse(formula)[0]].append((no,method,phase))
    elem=pd.read_csv(props,index_col='element',float_precision='round_trip')
    assert elem.shape==(112,31)
    full=set(elem.index[np.isfinite(elem.values).all(axis=1)])
    tainted={r['source_group'] for r in direct.values() if r['decision']=='wrong_source'}
    # Build the collision graph *before* any exclusions, including untrusted rows.
    all_keys=defaultdict(list)
    parsed={}
    for i,r in enumerate(ward,1):
        try:
            parsed[i]=parse(r['composition'])
            all_keys[parsed[i][0]].append(i)
        except ValueError:
            pass
    log=[]
    selected=[]
    overlaps=[]
    used=set()
    for i,(r,line) in enumerate(zip(ward,text),1):
        gfa=r['glass_forming_category']
        raw=r['composition']
        fields=line.split()
        rule=direct[i]
        source=rule['source_group']
        assert i==r['id'] and gfa in CLASSES and fields[0]==raw.replace(' ','') and fields[1]==gfa
        assert rule['code'].lower() in norm(' '.join(r['source'])),i
        if rule['decision']=='experiment':
            assert all(norm(link)==source or norm(link).endswith('/pii/'+norm(metadata[source]['pii']))
                       for link in r['source'])
        rep=dict(row=i,original=raw,gfa=gfa,source_group=source,reference=' | '.join(r['source']),
                 provenance=rule['decision'],key='',system='',formula='',linked_rows='',linked_sources='',
                 hand_rows='',hand_method='',hand_phase='',missing_elements='',
                 Dmax_json=r['data'].get('D_max'),Dmax_bmg=fields[2])
        bad=[]
        if rule['decision'] not in ('experiment','handbook'):bad.append(rule['decision'])
        if source in tainted:bad.append('inconsistent_source_series')
        if len(fields)!=5 or fields[0]!=raw:bad.append('columns_or_spaces')
        if i not in parsed:bad.append('syntax')
        if i in parsed:
            key,formula,names,total,repeated=parsed[i]
            system=key.split('|')[0]
            group=all_keys[key]
            sources={direct[j]['source_group'] for j in group}
            classes={ward[j-1]['glass_forming_category'] for j in group}
            rep.update(key=key,system=system,formula=formula,raw_total=float(total),
                       linked_rows=' '.join(map(str,group)),linked_sources=' '.join(sorted(sources)),
                       missing_elements=' '.join(sorted(names-full)))
            for part,(specs,refs,targets) in protected_sets.items():
                relation=[]
                ids=set(sources)|{norm(rule['code'])}
                hit=sorted(ids&refs)
                if {'10.18126/m2662x','10.1016/j.actamat.2018.08.002'}&refs:
                    hit.append('Ward2018_release')
                if f'Ward2018-{i:05d}' in targets.values():relation.append('obs_id')
                if hit:relation.append('reference')
                same=[s for s,a in specs.items() if a==names]
                larger=[s for s,a in specs.items() if a<names]
                if same:relation.append('system')
                if larger:relation.append('superset')
                if key in targets:relation.append('exact')
                rep[part]='|'.join(relation)
                if relation:
                    bad.extend(part+'_'+a for a in relation)
                    overlaps.append(dict(row=i,formula=raw,gfa=gfa,key=key,part=part,relation='|'.join(relation),
                                         systems=' '.join(same+larger),source_group=source,references=' '.join(hit),
                                         reference_mode='direct' if source in refs else ('same_key_or_alias' if hit else ''),
                                         protected_obs_id=targets.get(key,'')))
            if not 2<=len(names)<=6:bad.append('arity')
            if names-full:bad.append('missing_properties')
            if repeated:bad.append('zero_or_repeated_element')
            if abs(total-100)>Fraction(1,10) and total!=1:bad.append('sum')
            if len(classes)>1:bad.append('class_conflict')
            if len(sources)>1:bad.append('multi_source_key')
            if rule['decision']=='handbook':
                items=history[key]
                modes={v[1] for v in items}
                phases={v[2] for v in items}
                rep.update(hand_rows=' '.join(str(v[0]) for v in items),
                           hand_method=' '.join(sorted(modes)),hand_phase=' '.join(sorted(phases)))
                if len(names)!=3:bad.append('nonternary_handbook')
                if not items:bad.append('no_handbook_correspondence')
                elif modes!={'meltspin'}:bad.append('method_ambiguous')
                elif phases!={('AM' if gfa=='Ribbon' else 'CR')}:bad.append('phase_mixed_or_inconsistent')
                assert gfa in ('Ribbon','None') and fields[2]==('0.2' if gfa=='Ribbon' else '0')
            elif rule['decision']=='experiment':
                if gfa!='BMG':bad.append('nonhandbook_negative')
                y=r['data'].get('D_max')
                if y is None or not np.isfinite(y) or y<1 or fields[2] in ('Unknown','None') or float(fields[2])!=y:
                    bad.append('no_joint_Dmax_ge1')
                core,_,opt=rule['elements'].partition('+')
                required=set(core.split('-'))
                if not required<=names<=required|set(opt.split('-')):bad.append('system_source_disagreement')
                if len(group)>1:bad.append('repeated_BMG')
            if key in used:bad.append('duplicate_key')
            if not bad:
                assert parse(formula)[0]==key
                used.add(key)
                selected.append(dict(obs_id=f'Ward2018-{i:05d}',formula=formula,system=system,key=key,
                                     source_group=source,gfa=gfa))
        log.append(dict(**rep,accepted=not bad,reasons='|'.join(bad)))
    pool=pd.DataFrame(selected)
    assert len(pool)==pool.key.nunique() and pool.obs_id.is_unique and set(pool.gfa)==CLASSES
    for specs,refs,targets in protected_sets.values():
        assert set(pool.key).isdisjoint(targets) and set(pool.source_group).isdisjoint(refs)
        assert not any(a<=set(s.split('-')) for a in specs.values() for s in pool.system.unique())
    out.mkdir(exist_ok=True,parents=True)
    chains=[]
    for k,group in all_keys.items():
        if len(group)<2:continue
        refs=sorted({direct[i]['source_group'] for i in group})
        cats=sorted({ward[i-1]['glass_forming_category'] for i in group})
        chains.append(dict(key=k,n=len(group),ward_rows=' '.join(map(str,group)),sources=' | '.join(refs),
                     classes=' '.join(cats),cross_reference=len(refs)>1,conflict=len(cats)>1,
                     labels=protected_sets['labels'][2].get(k,''),training_blocked=protected_sets['training_blocked'][2].get(k,''),
                     kept=k in used))
    write(out/'chains.csv',chains)
    write(out/'pool.csv',selected)
    write(out/'filter_log.csv',log)
    write(out/'overlap.csv',overlaps)
    audit=pd.DataFrame(log)
    write(out/'sources.csv',audit.groupby(['source_group','provenance','gfa'],as_index=False).agg(
        rows=('row','size'),kept=('accepted','sum'),systems=('system','nunique')))
    saved=pd.read_csv(out/'pool.csv',keep_default_na=False)
    pd.testing.assert_frame_equal(saved,pool)
    meta=dict(raw=len(ward),kept=len(pool),classes=pool.gfa.value_counts().to_dict(),
              groups=pool.source_group.nunique(),systems=pool.system.nunique(),elements_complete=len(full),
              multi_source_keys=sum(r['cross_reference'] for r in chains),class_conflict_keys=sum(r['conflict'] for r in chains),
              exact_matches={part:len({r['protected_obs_id'] for r in overlaps if r['part']==part and r['protected_obs_id']})
                             for part in protected_sets},
              drop_flags=dict(Counter(q for row in log for q in row['reasons'].split('|') if q)),
              sha256={path.name:sha(path) for path in [archive,book,props,HERE/'metadata.csv',HERE/'sources.csv',Path(__file__),
                      base/'labels.csv',base/'training_blocked.csv',out/'pool.csv']})
    (out/'checks.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(meta)
    print(pool.groupby(['source_group','gfa']).size())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    opt=parser.parse_args()
    main(opt.base,opt.out)

"""Mutation tests of the actual CSV intake. Scratch data must remain outside the release."""
import sys,argparse,re,csv
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay import fixture
from guard import bootstrap,validate,check,Invalid

def run(lit,scratch):
    scratch=scratch.resolve()
    fit=bootstrap(lit)
    import pandas as pd
    cfg,x=fixture(fit,scratch)
    base=x.copy()
    _,lab,ext=fit.load(fit.js(fit.L/'config.json'))
    laws=lab.loc[lab.system=='Ag-Mg-Yb','originating_doi'].iloc[0]
    outside=ext.loc[ext.system=='La-Mg-Ni','originating_doi'].iloc[0]
    canonical=x.originating_doi.iloc[0]
    # Synthetic identities when a probe specifies a different publication or protocol.
    new=base.copy()
    new['obs_id']=['fixture_'+str(i) for i in range(len(new))]
    evidence=[]
    def trial(name,df,target,options=None):
        config=dict(cfg,**(options or {}))
        path=scratch/(name+'.csv');fit.write(path,df)
        config['new_csv']=str(path)
        def attempt(guarded):
            try:
                if guarded:
                    _,d,b,splits=validate(fit,config)
                else:
                    _,d,b=fit.load(config)
                    splits=list(fit.folds(d,b,config))
                sizes={s:len(t) for s,t,_ in splits}
                return str(sizes[df.system.iloc[0]])+'/'+str(sizes['blocked'])
            except Invalid as e:
                return 'missing_property' if str(e).startswith('Ward properties Te ') else str(e)
            except AssertionError:return 'rejected'
        raw=attempt(False);safe=attempt(True)
        check(safe==target,(name,target,raw,safe))
        evidence.append(dict(case=name,loader=raw,guarded=safe,expected=target,passed=True))
    def cell(df,k,val):
        z=df.copy()
        if isinstance(val,str):z[k]=z[k].astype(object)
        z.loc[z.index[0],k]=val
        return z
    trial('promotion',base,'120/26')
    trial('new_ids_same_system',new,'120/26')
    perm=base.iloc[::-1].copy()
    perm['formula']=perm.formula.map(lambda s:''.join(re.findall('[A-Z][a-z]?[0-9.]+',s)[::-1]))
    trial('reverse_rows_elements',perm,'120/26')
    for k,val in [('accepted',0),('critical_verified',0),('fully_amorphous',0),('open_low',1),('open_high',1),
                  ('low',0),('high',8),('geometry','sheet'),('units','cm'),('system','B-Co-W'),
                  ('method','other'),('formula','B0Co60Mo40'),('originating_doi','unknown')]:
        target='open_bounds' if k.startswith('open_') else 'originating_doi' if k=='originating_doi' else 'rejected'
        trial('invalid_'+k,cell(base,k,val),target)
    trial('zero_diameter',base.assign(low=0,high=0),'rejected')
    trial('constant_diameter',base.assign(low=1,high=1),'rejected')
    trial('four_points',base.iloc[:4],'rejected')
    trial('blank_location',cell(base,'location','  '),'location')
    trial('missing_date',cell(base,'first_seen','pending'),'first_seen')
    trial('bounds_omitted',base.drop(columns=['open_low','open_high']),'open_bounds')
    trial('method_spaces',base.assign(method=' Cu_mould_rod_XRD '),'method_spacing')
    trial('spaces_in_id',cell(base,'obs_id','id split'),'obs_id_spacing')
    trial('same_id_twice',cell(base,'obs_id',base.obs_id.iloc[1]),'obs_id_collision')
    trial('id_of_other_observation',cell(base,'obs_id',ext.loc[ext.system=='La-Mg-Ni','obs_id'].iloc[0]),'external_id_collision')
    trial('new_value_same_external_id',cell(cell(base,'low',2.5),'high',2.5),'external_id_collision')
    trial('r9_id_without_supersede',cell(base,'obs_id',lab.obs_id.iloc[0]),'rejected')
    trial('missing_replacement',base,'rejected',dict(supersede=[lab.obs_id.iloc[0]]))
    duplicate=base.iloc[[0]].copy()
    duplicate['obs_id']='duplicate'
    duplicate['formula']='B24Mo62Co114'
    trial('same_nominal_after_normalizing',pd.concat([base,duplicate],ignore_index=True),'rejected')
    trial('unverified_sum',cell(cell(base,'formula','B24Mo62Co114'),'rounding_verified',0),'rejected')
    trial('verified_scaled_nominal',cell(base,'formula','B24Mo62Co114'),'120/26')
    # Different series with equivalent DOI and identical nominal, method and labels.
    other=new.assign(series_id='duplicate_series',originating_doi='https://doi.org/'+canonical.upper())
    trial('same_source_second_series',pd.concat([base,other],ignore_index=True),'rejected')
    trial('independent_protocol',pd.concat([base,other.assign(method='independent_protocol')],ignore_index=True),'120/26')
    for name,doi in [('plain',laws),('case','  '+laws.upper()+'  '),('resolver','https://doi.org/'+laws),
                     ('encoded','https://dx.doi.org/'+laws.replace('/','%2F')),('prefix','doi: '+laws),
                     ('nested','doi: https://doi.org/'+laws)]:
        trial('shared_'+name,new.assign(originating_doi=doi),'91/26')
    trial('shared_alias',new.assign(originating_doi='alt'), '91/26',dict(source_aliases={'alt':laws}))
    trial('shared_alias_chain',new.assign(originating_doi='alt'),'91/26',dict(source_aliases={'alt':'preprint','preprint':laws}))
    trial('cycle',new.assign(originating_doi='alt'),'alias_cycle',dict(source_aliases={'alt':'preprint','preprint':'alt'}))
    trial('two_destinations',new.assign(originating_doi='alt'),'conflicting_alias',dict(source_aliases={laws:'a','https://doi.org/'+laws:'b'}))
    trial('blocked_shared_url',new.assign(originating_doi='https://doi.org/'+outside),'120/20')
    trial('withdrawn_url',base,'120/20',dict(exclude_sources=['https://doi.org/'+outside]))
    trial('forbidden_source',base,'rejected',dict(exclude_sources=['doi:'+canonical]))
    trial('unavailable_properties',new.assign(system='B-Co-Te',formula=new.formula.str.replace('Mo','Te',regex=False)),'missing_property')
    trial('unknown_element',new.assign(system='B-Co-Xx',formula=new.formula.str.replace('Mo','Xx',regex=False)),'rejected')
    # Confirm independently that Ward's feature code cannot compute this new system.
    try:fit.mesh.features('B-Co-Te',fit.np.array([[.12,.57,.31]]))
    except ValueError as exc:check('Missing Ward table data' in str(exc),'wrong rejection')
    else:raise RuntimeError('Missing property was silently imputed')
    with (scratch/'challenges.csv').open('w',encoding='utf8',newline='') as file:
        out=csv.DictWriter(file,evidence[0].keys(),lineterminator='\n');out.writeheader();out.writerows(evidence)
    print('OK',len(evidence),'cases')
    for r in evidence:
        if r['loader']!=r['guarded'] and '/' in r['loader']:print(r['case'],r['loader'],'->',r['guarded'])
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--lit',type=Path,default=Path('literature_models'))
    ap.add_argument('--scratch',type=Path,required=True)
    run(**vars(ap.parse_args()))

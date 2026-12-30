"""W12. Independent checks of compositional units and candidates. No model predictions."""
from chem import *

def sig(form):
 v=decode(norm(form))
 assert len(v)==3 and abs(sum(v.values())-100)<1e-5,form
 return tuple((e,round(x,6))for e,x in sorted(v.items()))

def render_dict(m):
 return ''.join(e+('%0.6f'%x).rstrip('0').rstrip('.')for e,x in m.items())
def loc(pub):
 return obj(pub+'.pdf.meta.json')['source']

def charge():
 # Column 2 contains the printed at.% formula when the author supplied one.
 # Column 3 always holds the independently printed wt.% composition.
 pairs=[
 ('CN110172649B','Cu47.5Zr45.1Al7.4','Cu41.17Zr56.11Al2.72','p. 6 §§0048-0051','Cu','>=5','mask, Fig. 2 sample 1, Fig. 3 HRTEM'),
 ('CN110172649B','Cu50Zr43Al7','Cu43.59Zr53.82Al2.59','p. 7 §§0063-0068,0070','Cu','<5','mask, Fig. 2 control'),
 ('CN101550522A','Ti44.10Cu37.04Zr9.80Ni7.06Sn2','Ti35.13Cu39.16Zr14.87Ni6.89Sn3.95','p. 7 step 1','','','quinary, mass conversion control'),
 ('CN106119589A','','Au60.70Sn15.95Ga23.35','p. 10 §0065','','','printing feedstock, no rods')
 ]
 out=[]
 for pub,at,wt,locator,rest,b,why in pairs:
  w=decode(wt);q=to_atom(w)
  v=decode(at) if at else {}
  rem=round(100-sum(x for e,x in v.items()if e!=rest),5) if rest else ''
  if rest:assert rem==v[rest] and key(v)in msk
  dev=max(abs(q[e]-x)for e,x in v.items())if v else None
  if dev is not None:assert dev<.01
  out.append([pub,locator,at,wt,rest,rem,render_dict(q),''if dev is None else round(dev,6),b,why,loc(pub)])
 write('unit_controls.csv','publication,locator,printed_at_percent,printed_wt_percent,remainder_element,calculated_remainder_at_percent,secondary_at_percent_from_wt,max_abs_delta_at_percent,masked_bound_mm,excluded_reason,url',out)

def formulas():
 # Nominal dimension strings are used for manual checks only. No labels are extrapolated from them.
 forms=[
 ('US5725684A','Fig. 7 col. 6','Nd90-xFexAl10',[10,20,25,30,35,40,45,50],'prior mask, map already read in round5'),
 ('CN112210729A','examples and §0049','Mg70-xZn30Cex',[2,4,6,8],'ribbons 1–2 mm wide, 20–30 micrometres thick'),
 ('CN121137489A','example 1, §§0027,0053','(Tm67Cu33)80Al20',[None],'melt-spun strip'),
 ('CN101570837A','§§0043–0044','(Zr0.7Ti0.2Ta0.1)80(Cu0.55Ni0.30Pt0.15)17Be3',[None],'7 elements, only the first cluster looks ternary'),
 ('CN102915820A','§0051','(Co0.6Fe0.3Ni0.1)69(B0.811Si0.189)26Nb5',[None],'6 elements, rod 4 mm'),
 ('CN108531834A','p. 6 §0038','(Fe0.9Ni0.1)36Cr23Mo18(C0.9P0.1)15B6Y2',[None],'8 elements, full charge line. §0036 shorter and incomplete'),
 ('CN102758151B','p. 6 Table 2 final row','(Fe71.2B24Y4.8)96Nb4',[None],'quaternary comparator, thermal data')
 ]
 out=[]
 for pub,locator,expr,xs,decision in forms:
  for x in xs:
   v=decode(expr,{'x':x}if x is not None else None)
   assert v and abs(sum(v.values())-100)<1e-5
   if pub=='US5725684A':assert key(v)in msk
   if pub=='CN121137489A':assert v==dict(Tm=53.6,Cu=26.4,Al=20.)
   if pub=='CN112210729A':assert len(v)==3
   out.append([pub,locator,expr,x,render_dict(v),key(v),len(v),int(key(v)in blocked),decision])
 write('formula_controls.csv','publication,locator,expression,x,calculated_at_percent,elements,count,screened_out,reason',out)

def pt():
 # Tab. 2. Read nominal atomic fractions, never backsolve for chemical identity.
 a='Pt80P20 Pt77.5Si22.5 Pt71B29 Pt76P20B4 Pt80P12.5Si7.5 Pt75Si20B5 Pt71Cu6Si23 Pt71Ni6Si23 Pt71Co6Si23 Pt73Ag3Si16P6Ge2 Pt75Cr5P20 Pt65Ni9B26 Pt75Ni5B5P15'.split()
 vals=[.962,.959,.978,.957,.963,.960,.931,.933,.937,.928,.943,.940,.947]
 out=[]
 for pub,index,s in [('US8361250B2',i+1,s)for i,s in enumerate(a)]+[('CN102317482B',5,'Pt80P12.5B7.5'),('US9119447B2',9,'Pt71Cu6Si23')]:
  v=decode(s);w=v['Pt']*masses['Pt']/sum(masses[e]*x for e,x in v.items())
  printed=vals[index-1]
  out.append([pub,index,s,printed,round(w,7),round(w-printed,7),int(round(w,3)==printed),'../../w11/noble/'+pub+'_tab2.png'])
  assert P(out[-1][-1]).is_file()
 assert out[4][6]==1 and out[13][6]==0 and out[8][6]==0 and out[14][6]==0
 write('pt_control.csv','publication,row,formula_at_percent,printed_Pt_weight_fraction,secondary_Pt_weight_fraction,delta,nearest_three_places_agree,asset',out)

def findings():
 second=rows('../../../round8/light/excluded.csv')
 assert set(r['system']for r in second)==blocked
 assert any(r['system']=='Al-Fe-Nd' and r['prior']=='1'for r in second)
 nine=rows('../../../round8/Dmax_строго.csv',';')
 assert {q['Система'] for q in nine}==strict
 old_comp={sig(v['Состав, ат.%'])for v in prior}
 assert len({r['Система']for r in prior})==len(used)
 assert sum(x['Система']=='Ag-P-Pt'and bool(x['Численный Dmax, мм'])for x in prior)==4
 allscan=rows('candidates.csv')
 ptr=[]
 for r in allscan:
  if not r['candidate'] or r['blocked']=='1':continue
  v=decode(r['candidate'])
  if len(v)!=3 or min(v.values())<=0:continue
  f=sig(r['candidate'])
  ptr.append([r['publication'],r['elements'],r['kind'],r['candidate'],r['w11_same_string'],r['prior_system'],int(f in old_comp),r['path'],r['locator']])
 write('prior_comp_check.csv','publication,elements,kind,candidate,w11_same_string,prior_system,matched_previous_reserve_formula,path,locator',ptr)
 h=P('../../w11/noble/reserve.csv').read_text(encoding='utf-8-sig').splitlines()[0]
 out=[]
 for z,label in [('Nd60Fe30Ga10','solid'),('Nd70Fe20Ga10','dotted')]:
  v=sig(z);assert v not in old_comp
  system=key(dict(v));assert system not in blocked and system not in used
  assert any(x['candidate']==z and x['publication']=='US5725684A' and x['w11_same_string']=='0'for x in allscan)
  out.append([system,z,'sample','2',loc('US5725684A')+'#page=17',
   'PDF p. 17, sheet 16, Fig. 18, '+label+' trace, 2 mm phi. PDF p. 23, col. 8.',
   'Размер образца для магнитной петли. Нет индивидуальной XRD или предельного диаметра. Условия инжекции и цилиндрическая медная форма из кол. 5 указаны прямо для ряда с Al. Для Ga отдельного описания литья нет.',
   'Inoue_US5725684A_Fig18_Ga_magnetization','US5725684A_17.png',''])
 assert len({sig(row[1])for row in out})==len(out) and all(P(row[8]).is_file()for row in out)
 write('reserve.csv',h,out)
 assert {r['kind']for r in rows('reserve.csv')}=={'sample'}
 return dict(exclusion_set=len(msk),strict_systems=len(strict),Ag_P_Pt_numeric_control=4,old_reserve_records=len(prior),old_reserve_compositions=len(old_comp),old_reserve_systems=len(used),new_samples=len(out),new_bounds=0,new_exact=0,new_series=0)

def inventory_check():
 src=[]
 for meta in sorted(P().glob('*.meta.json')):
  v=obj(meta);f=P(v['name'])
  if v.get('sha256'):
   assert hashlib.sha256(f.read_bytes()).hexdigest()==v['sha256'] and f.stat().st_size==v['size']
  src.append([f.name,v['source'],v['time'],v.get('status',''),v.get('error',''),v.get('pages',''),v.get('sha256','')])
 write('sources.csv','file,url,when_UTC,status,error,pages,sha256',src)
 reg=rows('registry.csv')
 allorig=rows('all_local.csv')
 assert all(hashlib.sha256((base/i['path']).read_bytes()).hexdigest()==i['sha256']for i in allorig)
 systems=rows('groups.csv')
 large=[row for row in systems if row['blocked']=='0'and int(row['fixed'])>=5]
 unique=[x for x in large if x['prior_system']=='0']
 write('review_groups.csv','publication,family,system,n_fixed_strings,system_seen_in_prior,prox,prior_hits_only',[[r[k]for k in ['publication','family','elements','fixed','prior_system','proximity','all_in_w11']]for r in large])
 return dict(raw_sources_success=sum(bool(a[-1])for a in src),local_pdfs=sum(bool(a[-1]) and a[0].endswith('.pdf') for a in src),all_html=len(allorig),chosen_html=len(reg),pubs=len({x['publication']for x in reg}),families=len({x['family']for x in reg if x['family']}),unassigned_pubs=sorted({x['publication']for x in reg if not x['family']}),all_expressions=dict(Counter(x['kind']for x in rows('candidates.csv'))),large_publication_systems=len(large),large_outside_prior=len(unique),large_outside_prior_systems=sorted({r['elements']for r in unique}),old_files_not_in_w11=sum(r['w11_file']=='0'for r in allorig))

if __name__=='__main__':
 examples();charge();formulas();pt()
 ans={**inventory_check(),**findings()}
 P('check.json').write_text(json.dumps(ans,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
 print(ans)

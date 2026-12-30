"""Targeted local extraction. English text selected for methods, diameters and phases.
Tables are transcriptions of visually read cells already checked by audit.py.
"""
from audit import *
notes={
'lac':{
1:[('Abstract','The BMGs of La57.5Al32.5C10, La60Al30C10 and La62.5Al27.5C10 with the maximal diameters up to 3 mm can be synthesized.'),
 ('2. Experimental','Ingots of La100−x−yAlxCy (20 ≤ x ≤ 35, 5 ≤ y ≤ 15, 30 ≤ x + y ≤ 45) were prepared by arc-melting mixtures of lanthanum (99.5 mass%), aluminum (99.99 mass%) and graphite (99.99 mass%) in a high-purified argon atmosphere. The ingots were remelted four times')],
2:[('2. Experimental, continued','to ensure the homogeneity. Rod-shaped specimens with different diameters from 1 mm to 4 mm were prepared by copper mold casting. Phase structure of the rods was examined using a Brucker AXS D8 X-ray diffractometer (XRD) with Cu Kα radiation. Glass transition, crystallization and melting behavior of the samples were characterized using a Netzsch DSC 404C differential scanning calorimeter (DSC) under a high-purified argon atmosphere at a constant heating rate of 0.33 K/s.'),
 ('3.1. Glass formation and thermal properties of La–Al–C BMGs','Fig. 1 shows the composition range for the formation of bulk metallic glasses in La–Al–C system. La57.5Al32.5C10, La60Al30C10 and La62.5Al27.5C10 alloys exhibit the best glass-forming ability in this system. The dc of the three alloys is up to 3 mm confirmed by broad X-ray diffraction peaks for typical amorphous structure, as shown in Fig. 2. The BMG samples (the rods in diameter of at least 1 mm) can be produced in a wide composition range with La atomic concentration from 55% to 70%, Al atomic concentration from 20% to 35%, and C atomic concentration from 5% to 15%.'),
 ('3.1. Selection of the C = 10 at.% line','According to the results in Fig. 1, we chose the La–Al–C BMGs with a fixed C content of 10% as typical samples to investigate the influence of Al content on the properties in the following studies because of these alloys with high GFA and large composition change.')],
3:[('3.1. Thermal analysis','The melting behaviors of these five alloys exhibit multi-peak characteristics far from eutectic point.')],
4:[('3.4. Mechanical properties','All of the samples exhibit brittle fracture without any plasticity and the tested rods were broken into pieces like the most situations for La-, Mg- and Fe-based brittle BMGs after the compressive test.')],
5:[('4. Summary','The fully glassy rods can be synthesized up to 3 mm for La57.5Al32.5C10, La60Al30C10 and La62.5Al27.5C10 alloys by copper mold casting.')]},
'jncs':{
1:[('2. Experimental','Master alloys with nominal chemical compositions of La60Al30−xGaxC10 (x = 0, 2, 4, 6 and 8 at.%) were prepared by arc melting La (99.5 mass%), Al (99.99 mass%), Ga (99.99 mass%) and C (99.99 mass%) in a water-cooled copper crucible under a Ti-gettered argon atmosphere. From the master alloys, ribbon samples of 0.02 mm thick and 2 mm wide were prepared by melt spinning, and cylindrical rods with diameters from 2 to 7 mm were fabricated using injection copper mold casting method under an argon atmosphere.'),
 ('2. Experimental, temperature accuracy','The glass transition temperature (Tg), the onset crystallization temperature (Tx), the melting temperature (Tm) and the liquidus temperature (Tl) of the metallic glasses were determined with an accuracy of ±1 K.')],
2:[('3. Results','Bulk metallic glasses in simple ternary La–Al–C system with high content of carbon were synthesized by copper mold casting, and the critical diameter (dc) for glass formation reached 3 mm and 2 mm at the compositions of La60Al30C10 and La65Al25C10 (at%), respectively.'),
 ('3. Results, diameter test','Further increase in the sample diameter results in the appearance of crystalline phases, and hence the dc of the La60Al30 − xGaxC10 alloys are 3 mm at x = 0, 4 mm at x = 2, 6 mm at x = 4, 4 mm at x = 6, and 2 mm at x = 8.')],
3:[('3. Results, annealed glass','For studying the crystallization products of the La–Al(–Ga)–C BMGs, the glassy alloys were annealed for 600 s at 800 K, which is higher than the offset temperatures of crystallization determined from the DSC curves in Fig. 3.'),
 ('3. Results, phases','It is found that the annealed La60Al30C10 alloy consists of AlLa3, La3Al11, LaC2, α-La, Al2La and unknown phases. Substituting Al in the La–Al–C glassy alloy with Ga element resulted in the changes in the crystallization products, which are AlLa3, La3Al11, LaC2, α-La, Al2.12La0.88, Al3La, GaLa and unknown phases for the Ga containing alloys.')],
4:[('4. Discussion, phases','From Fig. 4, it is seen that the crystallization products of La60Al30C10 glassy alloy contain six different phases at least, indicating that the crystallization process of La60Al30C10 BMG is complex and the phase competition during rapid solidification may lead to high GFA.')],
5:[('5. Conclusions','The glass-forming ability of La–Al–C system can be significantly improved by the addition of Ga with a proper content to form similar element pair Al–Ga in the alloys and the critical diameter of La60Al26Ga4C10 glassy alloy reaches 6 mm.')]}}
figs={'lac':{2:[1,2,3],3:[4],4:[5,6,7]},'jncs':{2:[1,2,3],3:[4],4:[5]}}
tables={'lac':{3:[('Intermetallics_T1.csv','Table 1. Critical diameter, thermal properties and glass-forming parameters. The dimensionless Trg is given the unit (K) in the heading of the original table.'),('Intermetallics_T2.csv','Table 2. Physical and compressive properties. The pm columns retain the ± terms.')]},
 'jncs':{3:[('JNCS_T1.csv','Table 1. Critical diameter, thermal and mechanical properties. x is the Ga content in atomic percent. The source marks unreported Kc with a dash.')],4:[('JNCS_T2.csv','Table 2. Elastic properties. Formula expanded from the composition line.')]} }
def clean(s):
 return re.sub(r'\s+',' ',s).strip().replace('LaeAleC','La–Al–C').replace('LaeAl','La–Al').replace('stressestrain','stress–strain').replace('¼','=').replace('\x01','−').replace('i.e.,(a)','i.e., (a)').replace('gure','gure').replace('ﬁ','fi').replace('ﬃ','ffi').replace('Table 1','Table 1')
index=[]
for k,d in docs.items():
 root=P(k);(root/'assets').mkdir(parents=True,exist_ok=True)
 records_out=[]
 md=['# '+d.metadata['title'],'','Selected source passages, figures and tabular records. Editorial section labels provide context. See the linked page images for original typography.','']
 for i,p in enumerate(d,1):
  page_no=i+offset[k]
  assert f'{page_no}' in p.get_text()
  md.extend([f"## PDF {i} · journal p. {page_no}",'',f'[Source page](../{k}_{i}.png)',''])
  order=0
  def emit(typ,content,**kwargs):
   global order
   order+=1
   block=dict(id=f'{k}-p{i:02d}-b{order:02d}',page=i,journal_page=page_no,order=order,type=typ,content=content,**kwargs)
   records_out.append(block)
   return block
  for label,t in notes[k][i]:
   b=emit('excerpt',t,locator=label)
   if k=='lac' and i==2 and order==1:b['continues_from']='lac-p01-b02'
   md.extend(['### '+label,'',t,''])
  for f,cap in tables[k].get(i,[]):
   rows=records(f)
   b=emit('table',cap,columns=list(rows[0]),rows=rows,asset='../'+f)
   md.extend([f'[{cap}](../{f})','', '| '+' | '.join(rows[0])+' |','|'+'---|'*len(rows[0])])
   md.extend('| '+' | '.join(r.values())+' |' for r in rows)
   md.append('')
  nums=figs[k].get(i,[])
  if not nums:continue
  imgs=sorted(p.get_image_info(),key=lambda item:(item['bbox'][0]>300,item['bbox'][1]))
  assert len(nums)==len(imgs)
  for no,img in zip(nums,imgs):
   cap=next(clean(b[4]) for b in p.get_text('blocks') if b[4].startswith(f'Fig. {no}.'))
   if k=='lac' and no==5:
    cap='Fig. 5. Relationship between glass transition temperature (Tg) and 2BV/RKα for La–Al–C bulk metallic glasses and other reported lanthanum-based bulk metallic glasses. Solid circles (●) represent our data of La–Al–C bulk metallic glasses. The other data are sourced from Refs. [18,21]. The dashed line indicates Eq. (2) with εᵥ^(T,crit) = 0.092.'
   if k=='lac' and no==7:cap=cap.replace('(sy)','(τy)')
   dest=f'assets/fig{no}.png'
   clip=fitz.Rect(*img['bbox'])
   p.get_pixmap(matrix=fitz.Matrix(3,3),clip=clip).save(root/dest)
   block=emit('figure','',asset=dest,bbox_pt=list(clip))
   block['caption_id']=emit('caption',cap)['id']
   md.extend([f'![Figure {no}]({dest})','',cap,''])
 (root/'blocks.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in records_out),encoding='utf8')
 (root/'document.md').write_text('\n'.join(md),encoding='utf8')
 check=[json.loads(line) for line in (root/'blocks.jsonl').read_text(encoding='utf8').splitlines()]
 ids={b['id'] for b in check}
 assert len(ids)==len(check)
 assert all((root/b['asset']).is_file() for b in check if 'asset' in b)
 assert all(b['caption_id'] in ids for b in check if b['type']=='figure')
 assert all((root/f).is_file() for f in re.findall(r'\]\(([^)]+)\)', '\n'.join(md)))
 for i in range(1,6):
  seq=[b['order'] for b in check if b['page']==i]
  assert seq and seq==list(range(1,len(seq)+1))
 obj=dict(source=names[k],sha256=expected[k],doi=doi[k],method='builtin_vlm',renderer='PyMuPDF, local',reason='Local processing only, outside submission excluded.',pdf_pages=5,requested_pages=list(range(1,6)),processed_pages=list(range(1,6)),reviewed_page_images=[f'../{k}_{i}.png' for i in range(1,6)],
 scope='Targeted extraction: material, article figures and tables, rod diameter, thermal, phase evidence. Excludes full transcription of prose and references.',language='English',blocks='blocks.jsonl',schema='One JSON object per excerpt, table, figure or caption. One-based page and order. Figure rectangles in points from top left. Table headers normalized to units in ASCII. Chemical formulae use inline digits.',markdown='document.md',image_review='All 5 source pages reviewed visually. Original table values checked against text and image. Figure captions tied to physical pages. All local links tested.',limitations='Figure 4 composition conflict between prose and legend. Unknown reflections left unidentified.' if k=='jncs' else 'Only five compositions explicitly tabulated as critical. Nineteen other sizes are treated as lower bounds.')
 write(root/'manifest.json',obj);index.append({'manifest':k+'/manifest.json','source':names[k],'sha256':expected[k]})
write('manifest.json',dict(documents=index,comparison='comparison24.csv',confirmed='primary.tsv',numerical_check='audit.json',report='notes.md',phase_markers='JNCS_fig4.csv'))

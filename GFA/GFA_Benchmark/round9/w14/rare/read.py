"""Independent readings of original panels and table. No benchmark data input.
Default checks the frozen files. --initial creates files once before any comparison.
"""
from images import *
from fractions import Fraction as F
import io
from math import hypot
here=P(__file__).absolute().parent
stamp=P('first_reading.json')
ce_doi='10.1016/j.intermet.2012.09.015'
ho_doi='10.1016/j.jmmm.2012.07.018'
la_doi='10.1016/j.intermet.2014.03.020'
# Pixel coordinates on the native JPG or the cropped page raster saved by images.py.
# For Ce, each tuple contains centre in Fig. 3a, Ga%, D_c, row in Fig. 1 and test of larger diameter.
ce3=[(122,70,4,3,2,'Ø4, пики'),(163,9,6,10,3,'нет'),(203,9,8,10,4,'Ø14, видны узкие пики на склоне'),
 (244,9,10,10,6,'нет'),(264,27,11,8,7,'нет'),(285,27,12,8,8,'нет'),(305,70,13,3,9,'нет'),(346,79,15,2,11,'Ø3, пики')]
# Fig.1 Ho. Rows top-to-bottom. First point x_px, Ho at.%, Al at.%, then marker sequence.
ho1=[(490,229,50,35,[2]),(520,281,52.5,32.5,[4,2]),(430,333,50,30,[3,7,4]),
     (460,385,52.5,27.5,[5,10,2,1]),(430,438,52.5,25,[4,5,5,1]),
     (460,490,55,22.5,[2,2,2]),(550,542,60,20,[2])]
# Fig.1 La. All symbols, independent of the numerical table, left-to-right within each row.
la1=[(482,430,55,35,[1,1,1]),(456,475,55,32.5,[1,3,2,1]),(430,521,55,30,[1,2,3,2]),
     (509,567,60,27.5,[1,3,1]),(482,613,60,25,[1,2,2,1]),(562,658,65,22.5,[2,2,1]),(535,704,65,20,[1,1,1])]
# Table 1 of Zhang et al., from the raster on p. 94.
laT=[('La57.5Al32.5C10',3,577,627,831,966,50,'0.60'),('La60Al30C10',3,562,621,820,952,59,'0.59'),
 ('La62.5Al27.5C10',3,556,619,796,968,63,'0.57'),('La65Al25C10',2,526,575,809,958,49,'0.55'),
 ('La67.5Al22.5C10',2,507,564,818,904,57,'0.56')]
def compose(names,pct):
 return ''.join(k+f'{a:g}'for k,a in zip(names,pct))
def triangle(label,rows,base_xy,apex_xy,span,symbols,leg):
 """Return all manual assignments, independently check geometry and nearest legend colour."""
 bx,by=base_xy;ax,ay=apex_xy
 image=Image.open(label+'_F1.png').convert('RGB')
 width=2*(ax-bx)
 # Centre pixel on the left border may be crossed by the black outline.
 def colour(x,y):
  return max([image.getpixel((x+i,y+j))for i in range(-2,3)for j in range(-2,3)],key=lambda v:max(v)-min(v))
 pal={m:colour(x,y)for m,(x,y)in leg.items()}
 out=[]
 for i,(x1,y,metal_left,Al,seq)in enumerate(rows,1):
  for col,d in enumerate(seq,1):
   x=round(x1+width*(col-1)*2.5/span)
   metal=metal_left+(col-1)*2.5
   other=100-metal-Al
   assert min(metal,Al,other)>0
   form=compose(symbols,[metal,Al,other])
   yf=(by-y)/(by-ay)
   estimated_Al=15+span*yf
   estimated_metal=50+span*((x-bx)/width-yf/2)
   assert max(abs(metal-estimated_metal),abs(Al-estimated_Al))<.12,form
   rgb=colour(x,y)
   best=min(pal,key=lambda d0:sum((p-q)**2 for p,q in zip(pal[d0],rgb)))
   assert d==best,(form,d,best,rgb,pal)
   out.append((i,col,x,y,form,metal,Al,other,d,round(estimated_metal,3),round(estimated_Al,3),str(rgb)))
 return out
def recompute(initial=False):
 outputs={}
 def emit(fn,hdr,entries):
  io1=io.StringIO(newline='')
  w=csv.writer(io1);w.writerow(hdr.split(','));w.writerows(entries)
  data=io1.getvalue().encode('utf-8-sig')
  if initial:
   assert not P(fn).exists(),fn
   P(fn).write_bytes(data)
  else:assert P(fn).read_bytes()==data,fn
  outputs[fn]=hashlib.sha256(data).hexdigest()
 ho=triangle('Ho',ho1,(250,645),(550,125),25,['Ho','Al','Co'],
       {1:(887,82),2:(887,121),3:(889,158),4:(889,199),5:(890,235),7:(892,269),10:(892,317)})
 la=triangle('La',la1,(166,795),(535,156),35,['La','Al','C'],{1:(813,261),2:(813,226),3:(813,191)})
 assert len(ho)==18 and len(la)==24
 assert {a[4]:a[8]for a in la if a[7]==10}=={**{a[0]:a[1]for a in laT},'La55Al35C10':1,'La70Al20C10':1}
 hdr='row_top,column_left,x_px,y_px,formula,RE_at_pct,Al_at_pct,other_at_pct,Dmm,RE_readback,Al_readback,colour_RGB'
 emit('Ho_fig1.csv',hdr,ho);emit('La_fig1.csv',hdr,la)
 emit('La_table1.csv','formula,Dmm,Tg,Tx,Tm,Tl,delta_T,Trg',laT)
 assert all(tx-tg==delta and abs(tg/tl-float(trg))<.006 for f,d,tg,tx,tm,tl,delta,trg in laT)
 reading=[]
 extra=[]
 def add(system,form,d,loc,asset,doi,note,alt=False):
  (extra if alt else reading).append([system,form,d,loc,asset,'https://doi.org/'+doi,note])
 ce_im=Image.open('Ce3.jpg').convert('L')
 coord=[]
 for j,(x,y,ga,d,level,upper)in enumerate(ce3,1):
  # Ga positions 2 and 16 at x=81,366; D=10,2 at y=9,79.
  gx=2+(x-81)*14/(366-81);dy=10-(y-9)*8/(79-9)
  assert abs(gx-ga)<.06 and abs(dy-d)<.09 and ce_im.getpixel((x,y))<90
  f=compose(['Ce','Ga','Cu'],[70,ga,30-ga])
  coord.append([f,x,y,ga,d,round(gx,2),round(dy,2),level,upper])
  note='Значение Dc по квадрату на графике. При нём XRD с гало.'
  if upper!='нет':note+=' Дополнительно '+upper+'.'
  if d==10:note+=' В аннотации для оптимальной области указан нижний предел 10 мм.'
  note+=' Материал формы и способ заполнения из доступных рисунков не установлены.'
  add('Ce-Cu-Ga',f,d,f'С. 1–5. Рис. 3a, квадрат {j} слева, x={ga} ат.%. Рис. 1, кривая {level} сверху.','Ce3.jpg',ce_doi,note)
 emit('Ce_fig3a.csv','formula,x_px,y_px,Ga_at_pct,Dmm,Ga_readback,D_readback,Fig1_row_top,larger_in_Fig1',coord)
 for i,j,x,y,f,metal,al,co,d,*_ in ho:
  loc=f'С. 4065, рис. 1, ряд {i} сверху, точка {j} слева, Al={al:g} ат.%.'
  if d==10:
   add('Al-Co-Ho',f,d,loc+' Рис. 2, красная кривая.','Ho_F1.png',ho_doi,'Треугольник, наклонное литьё при Ø10 мм. Гало, при Ø16 мм пики. При Ø8 мм гало после инжекции, это испытанный размер. Два способа литья.',True)
   continue
  note='Ø по легенде. Инжекция расплава в медную форму. Отдельная XRD для этого состава в статье не показана.'
  if metal<55:note+=' Содержание Ho ниже диапазона §2. Указано на рис. 1 и согласуется с §3.'
  if f=='Ho55Al25Co20':note+=' Тёмно-синий маркер Ø5 мм. Фиолетовый маркер Ø3 мм относится к Ho50Al30Co20.'
  add('Al-Co-Ho',f,d,loc,'Ho_F1.png',ho_doi,note)
 for idx,(f,d,*z)in enumerate(laT,1):
  q=next(t for t in la if t[4]==f)
  loc=f'С. 94, табл. 1, строка {idx}. С. 93, рис. 1, ряд {q[0]} сверху, точка {q[1]} слева.'
  note='Авторский критический диаметр стержня в медной форме.'
  if d==3:note+=f' Гало на рис. 2, кривая {idx} снизу.'
  else:note+=' В серии исследовали XRD. Для этого номинала отдельная дифрактограмма не приведена.'
  add('Al-C-La',f,d,loc,'La_T1.png',la_doi,note)
 fields='system,formula,Dmm,locator,asset,source,comment'
 assert len(reading)==30 and len(extra)==1
 emit('readings.csv',fields,reading);emit('Ho_tilt.csv',fields,extra)
 payload={'sources':{k:digest(f)for k,f in {**docs,**ce}.items()},
          'reading_files':outputs,'script':digest('read.py'),'renders':{n:digest(n)for n in ('Ho_F1.png','Ho_F2.png','La_F1.png','La_T1.png','Ce1.jpg','Ce2.jpg','Ce3.jpg')}}
 if initial:
  assert not stamp.exists()
  stamp.write_text(json.dumps(dict(**payload,created_utc=datetime.now(timezone.utc).isoformat()),indent=2,ensure_ascii=False),encoding='utf-8')
 else:assert all(obj(stamp)[k]==v for k,v in payload.items())
 print('Primary readings',len(reading),outputs['readings.csv'],'Ho plus tilt',len(ho),'La symbols',len(la))
if __name__=='__main__':recompute('--initial'in sys.argv)

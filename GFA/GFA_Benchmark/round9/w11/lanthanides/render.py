"""Re-create selected full pages and artwork locally. Run from the working copy. No network."""
from pathlib import Path
import os,sys
D=Path(__file__).resolve().parent
B=D.parents[2]
os.chdir(B)
sys.path.insert(0,str(B/'local_lib'))
import math
from PIL import Image,ImageDraw
from pathlib import Path
import pymupdf as pm
def aproof(f,names,scale=1.75):
 with pm.open(f)as doc:
  for n,name in names.items():
   doc[n-1].get_pixmap(matrix=pm.Matrix(scale,scale)).save(str(D/(name+'.jpg')),jpg_quality=96)
aproof('round9/light/Li08.pdf',{n:'Li08_'+str(n)for n in [3,4,5]},1.75)

aproof('round3/light/CN1900347A.pdf',{n:'CN1900347A_'+str(n)for n in [5,6,7,8]},1.3)
aproof('round4/light/CN100398687C.pdf',{n:'CN100398687C_'+str(n)for n in [6,7,8]},1.65)
aproof('round5/light/CN100560774C.pdf',{21:'SmMap'},1.4)

aproof('round4/light/CN100398687C.pdf',{5:'CN100398687C_5'},1.65)
aproof(D/'CN1294289C.pdf',{6:'CN1294289C_6'},1.3)
aproof(D/'CN1294289C.pdf',{n:'CN1294289C_'+str(n)for n in [7,8]},1.5)
with pm.open('round5/light/CN100560774C.pdf')as doc:
 doc[20].get_pixmap(matrix=pm.Matrix(6,6),clip=pm.Rect(365,180,555,300)).save(str(D/'SmLabel.png'))
Image.open('round3/light/SmCo1.gif').save(D/'Sm1.png')
def grid(key,pages,suffix='grid',cols=4,tw=240,th=314):
 from PIL import Image,ImageDraw
 doc=pm.open((Path('round4/light') if key=='CN100398687C' else D)/(key+'.pdf'))
 out=Image.new('RGB',(tw*cols,(th+19)*math.ceil(len(pages)/cols)),'#EBF1F6')
 for j,n in enumerate(pages):
  p=doc[n-1];f=min(tw/p.rect.width,th/p.rect.height)
  pix=p.get_pixmap(matrix=pm.Matrix(f,f))
  img=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
  x,y=j%cols*tw,j//cols*(th+19)
  out.paste(img,(x,y+18));ImageDraw.Draw(out).text((x+15,y+1),str(n),'black')
 out.save(D/(key+'_'+suffix+'.jpg'),quality=90)

grid('CN100398687C',range(6,10))
grid('CN1294289C',range(4,10))


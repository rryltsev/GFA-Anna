from light_tools import *
from PIL import Image,ImageDraw
def overview(file):
 with fitz.open(file)as doc:
  pages=list(range(len(doc)))
  ncols=5
  tw,th=184,242
  out=Image.new('RGB',(ncols*tw,th*((len(pages)+ncols-1)//ncols)),'#dddddd')
  draw=ImageDraw.Draw(out)
  for i,j in enumerate(pages):
   page=doc[j]
   z=min((tw-2)/page.rect.width,(th-2)/page.rect.height)
   pix=page.get_pixmap(matrix=fitz.Matrix(z,z))
   x,y=(i%ncols)*tw,(i//ncols)*th
   out.paste(Image.frombytes("RGB",(pix.width,pix.height),pix.samples),(x,y));draw.text((x+5,y+5),str(j+1),fill='red')
  out.save(P(file).stem+'_overview.png')
if __name__=='__main__':
 for f in sorted(P().glob('*.pdf')):
  if not P(f.stem+'_overview.png').exists():overview(f)

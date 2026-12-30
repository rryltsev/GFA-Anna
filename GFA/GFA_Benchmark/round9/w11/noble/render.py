from light_tools import *
def reproduce():
 img('SFS2007.pdf',[3,4,7],1.1)
 img('SFS2013.pdf',[5,8],1.1)
 img('CalWeiner.pdf',[6,8],1.11)
 img('CalPNAS20_SI.pdf',[1,2,3],1.25)
 img('CalPNAS14_SI.pdf',[1],.87)
 img('CalCoNiCu.pdf',[2],.97)
 img('CalPNAS20.pdf',[2,3],1.8)
 from PIL import Image
 for f in P().glob('US*.pdf'):
  with fitz.open(f) as d:
   sheet=Image.new("RGB",(256*5,330*2),'white')
   for i,p in enumerate(d):
    pix=p.get_pixmap(matrix=fitz.Matrix(.10,.10))
    sheet.paste(Image.frombytes("RGB",(pix.width,pix.height),pix.samples),((i%5)*256,(i//5)*330))
   sheet.save(str(f)[:-4]+'.png')
 for f in P().glob('US*.pdf'):img(str(f),[7,8] if f.name=='US8361250B2.pdf' else [8],.66)
 for f in P().glob('US*.pdf'):
  with fitz.open(f) as d:
   rc=(280,1837,1260,2785) if f.name.startswith('US2010') else (286,1392,1244,2060)
   d[7].get_pixmap(clip=fitz.Rect(rc)).save(f.stem+'_tab2.png')
   if f.name=='US8361250B2.pdf': d[0].get_pixmap(matrix=fitz.Matrix(.5,.5),clip=fitz.Rect(185,20,2320,920)).save(f.stem+'_top.png')
   rc=(475,2373,949,2552) if f.name.startswith('US2010') else (475,1765,949,1924)
   d[7].get_pixmap(matrix=fitz.Matrix(1.75,1.75),clip=fitz.Rect(rc)).save(f.stem+'_tab2_zoom.png')
 img('EP1548143B1.pdf',[4,5,6],1.65)
 from PIL import Image
 for f in P().glob('dmUS*.pdf'):
  with fitz.open(f) as d:
   pages=sorted(set([0]+list(range(max(1,len(d)-12),len(d)))))
   if not len(d):continue
   sheet=Image.new("RGB",(204*6,264*3),'white')
   for i,k in enumerate(pages):
    pix=d[k].get_pixmap(matrix=fitz.Matrix(.08,.08))
    sheet.paste(Image.frombytes("RGB",(pix.width,pix.height),pix.samples),((i%6)*204,(i//6)*264))
   sheet.save(str(f)[:-4]+'.png')
 for m,pages in [('10006112',[11,12]),('20130048152',[66,67,68,69,71,72,73,74,75,77]),('20150159240',[13,14]),('9863024',[18,19])]:
  img('dmUS'+m+'.pdf',pages,.405)
 from PIL import Image
 for f in P().glob('d2US*.pdf'):
  with fitz.open(f) as d:
   pages=sorted(set([0]+list(range(max(1,len(d)-12),len(d)))))
   if not len(d):continue
   sheet=Image.new("RGB",(204*6,264*3),'white')
   for i,k in enumerate(pages):
    pix=d[k].get_pixmap(matrix=fitz.Matrix(.08,.08))
    sheet.paste(Image.frombytes("RGB",(pix.width,pix.height),pix.samples),((i%6)*204,(i//6)*264))
   sheet.save(str(f)[:-4]+'.png')
 from PIL import Image
 for f in P().glob('d3US*.pdf'):
  with fitz.open(f) as d:
   pages=sorted(set([0]+list(range(max(1,len(d)-12),len(d)))))
   if not len(d):continue
   sheet=Image.new("RGB",(204*6,264*3),'white')
   for i,k in enumerate(pages):
    pix=d[k].get_pixmap(matrix=fitz.Matrix(.08,.08))
    sheet.paste(Image.frombytes("RGB",(pix.width,pix.height),pix.samples),((i%6)*204,(i//6)*264))
   sheet.save(str(f)[:-4]+'.png')
 img("d3US20170088933.pdf",[47,48,49,52],.393)
 for fn,pages in [('CalWeiner',[3]),('CalMarzwell',[13,14]),('CalHasegawa',[11,12]),('CalXLiu',[39,59]),('CalFloyd',[69]),('CalHoff',[45,86]),('CalKalten',[27])]:img(fn+'.pdf',pages,1.04)
 img('d2US20160076137.pdf',[21,22,23],.416)
 img('EP2396435B1.pdf',[6],1.83)
 from PIL import Image
 for file in ('JP6089400B2.pdf','CN102317482B.pdf','KR20110115605A.pdf'):
  with fitz.open(file) as d:
   ins=(8,9,10,11,12,13)
   sheet=Image.new("RGB",(1140,266),'white')
   for i,n in enumerate(ins):
    p=d[n-1];pix=p.get_pixmap(matrix=fitz.Matrix(185/p.rect.width,185/p.rect.width))
    sheet.paste(Image.frombytes("RGB",(pix.width,pix.height),pix.samples),(i*190,0))
   sheet.save(file[:-4]+'_atlas.png')
 for file,n,rc in [('JP6089400B2',11,(64,54,505,386)),('CN102317482B',9,(54,384,541,677)),('KR20110115605A',13,(68,60,463,346))]:
  with fitz.open(file+'.pdf')as d:d[n-1].get_pixmap(matrix=fitz.Matrix(2.4,2.4),clip=fitz.Rect(rc)).save(file+'_tab2.png')

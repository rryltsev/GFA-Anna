"""Render original PDFs locally for the independent reading. No external services."""
from papers import *
docs={'Ho':next((base/'round3/light').glob('Ho*.pdf')),
      'La':base/'round7/sources/zhang2014.pdf',
      'La2':base/'round7/sources/zhang2014 (1).pdf'}
ce={f'Ce{i}':base/f'expansion/rare/S0966979512003688-gr{i}.jpg' for i in (1,2,3)}
def digest(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def collect():
 hashes=[]
 for k,f in {**docs,**ce}.items():
  hashes.append([k,f.relative_to(base).as_posix(),digest(f)])
  if k in ce:
   target=P(k+'.jpg')
   target.write_bytes(f.read_bytes())
   assert digest(target)==digest(f)
   continue
  with fitz.open(f)as d:
   for j,page in enumerate(d,1):
    if j>3 and k!='Ho':continue
    page.get_pixmap(matrix=fitz.Matrix(1.48,1.48)).save(f'{k}_p{j}.png')
   if k=='Ho':
    d[1].get_pixmap(matrix=fitz.Matrix(4.5,4.5),clip=fitz.Rect(300,43,566,236)).save(f'Ho_F1.png')
    d[1].get_pixmap(matrix=fitz.Matrix(3.4,3.4),clip=fitz.Rect(300,238,566,423)).save(f'Ho_F2.png')
   if k=='La':
    d[1].get_pixmap(matrix=fitz.Matrix(3.7,3.7),clip=fitz.Rect(22,478,298,759)).save('La_F1.png')
    d[2].get_pixmap(matrix=fitz.Matrix(2.4,2.4),clip=fitz.Rect(15,36,584,194)).save('La_T1.png')
 write('assets.csv','source_id,original_path_GFA_Benchmark,sha256',hashes)
if __name__=='__main__':collect()

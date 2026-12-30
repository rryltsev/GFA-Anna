import pypdfium2 as pdfium
import sys
from pathlib import Path
here=Path(__file__).parent
src=here/(sys.argv[1]+'.pdf')
pdf=pdfium.PdfDocument(src)
out=here/sys.argv[1];out.mkdir(exist_ok=True)
for i,p in enumerate(pdf):
 t=p.get_textpage()
 txt=t.get_text_range()
 (out/f'{i+1}.txt').write_text(txt,encoding='utf8')
 print(i+1,len(txt),txt[:60].strip(),txt[-57:].strip())
 p.render(scale=float(sys.argv[2])/72).to_pil().save(out/f'{i+1}.png')

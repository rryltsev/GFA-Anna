from pathlib import Path
d=Path(__file__).parent.resolve()
code='\n'.join((d/(name+'.py')).read_text(encoding='utf8') for name in ('write','part2','part3','annex'))
exec(code)
from io import BytesIO
stage=BytesIO()
doc.save(stage)
filename=here/'report_rebuilt.docx'
with zipfile.ZipFile(here/'template4.docx') as ref,zipfile.ZipFile(stage) as src,zipfile.ZipFile(filename,'w',zipfile.ZIP_DEFLATED) as dst:
 for nm in src.namelist():
  b=src.read(nm)
  if nm in ['word/styles.xml','word/numbering.xml']:b=ref.read(nm)
  dst.writestr(nm,b)
print(filename,len(doc.paragraphs),len(doc.tables),len(doc.inline_shapes),len(refnew))

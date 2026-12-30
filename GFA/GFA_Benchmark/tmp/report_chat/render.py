import fitz, sys
from pathlib import Path as P
folder=P(__file__).parent
doc=fitz.open(folder/'word.pdf')
for i,pg in enumerate(doc,1):
    pieces=[b for b in pg.get_text('blocks') if b[1]>51 and b[1]<735]
    print(i,len(pg.get_text()),pieces[0][4][:38].replace('\n',' '),pieces[-1][4][-41:].replace('\n',' '),round(max(b[3] for b in pieces)))
    pg.get_pixmap(matrix=fitz.Matrix(1.05,1.05)).save(folder/f'p{i}.png')

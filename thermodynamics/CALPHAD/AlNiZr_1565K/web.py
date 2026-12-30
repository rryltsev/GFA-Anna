"""Автономная карта и фильтруемая таблица."""
from plots import *
import base64,io,json
d,c=assemble()
hs=dt('results/Hmix_forcedL.csv')
for r in d+c:
 h=hs.get(r['code'])
 for field in ['A_Hmix_forcedL_kJmol','A_minus_exp_kJmol']:
  r[field]=float(h[field]) if h else ''
fig=plt.figure(figsize=(7.15,6.97),dpi=190)
ax=fig.add_axes([0,0,1,1])
paint(ax,d,c,marks=False);fig.canvas.draw()
W,H0=fig.canvas.get_width_height()
for r in d+c:
 x,y=ax.transData.transform(ij(r));r['u']=round(float(x/W*1000),4);r['v']=round(float((1-y/H0)*1000*H0/W),4)
buf=io.BytesIO();fig.savefig(buf,dpi=190,format='png')
html=(root/'template.html').read_text()
payload=json.dumps(d+c,ensure_ascii=False,allow_nan=False,separators=(',',':')).replace('</','<\\/')
z=html.replace('@MAP@',base64.b64encode(buf.getvalue()).decode()).replace('@POINTS@',payload).replace('@HEIGHT@',f'{1000*H0/W:.5f}')
(out/'AlNiZr_91.html').write_text(z,encoding='utf-8')

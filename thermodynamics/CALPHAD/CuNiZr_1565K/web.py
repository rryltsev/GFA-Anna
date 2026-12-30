"""Interactive 119-point table and three local phase diagrams."""
from plots import *
import json,io,base64
d=builddata()
images={}
for T in (1565,1566,1568):
 fig=plt.figure(figsize=(7.15,6.97),dpi=185)
 ax=fig.add_axes([0,0,1,1]);paint(ax,d,marks=False,T=T);fig.canvas.draw()
 W,H0=fig.canvas.get_width_height()
 for r in d:
  x,y=ax.transData.transform(ij(r));r['u']=round(x/W*1000,4);r['v']=round((H0-y)/W*1000,4)
 buf=io.BytesIO();fig.savefig(buf,dpi=185,format='png');plt.close(fig)
 images[str(T)]='data:image/png;base64,'+base64.b64encode(buf.getvalue()).decode()
template=(root/'template.html').read_text()
z=template.replace('@MAPS@',json.dumps(images)).replace('@POINTS@',json.dumps(d,ensure_ascii=False,allow_nan=False,separators=(',',':')).replace('</','<\\/')).replace('@HEIGHT@',f'{1000*H0/W:.5f}')
(out/'CuNiZr_119.html').write_text(z,encoding='utf-8')

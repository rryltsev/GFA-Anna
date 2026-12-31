"""Generate the supplementary inventory, curvature check and diagnostic SVG."""
from calculate import BASE,read,write,R
from statistics import fmean

def main():
    obs=[r for r in read('comparison.csv') if r['T_K']=='673']
    q=next(r for r in obs if r['id']=='419')
    baseline=read('../../../BinaryCALPHAD/comparison157.csv')
    assert len(baseline)==157 and [r['id'] for r in baseline if not r['H_CALPHAD']]==['419']
    inventory=[]
    for r in baseline:
        extra=r['id']=='419'
        if extra:
            assert (r['pair'],float(r['xB']),r['T'],float(r['reference']))==('Na-Tl',0.5,'673',-12.04)
        inventory.append(dict(id=r['id'],pair=r['pair'],xB=r['xB'],T=r['T'],reference=r['reference'],
            origin=r['origin'],model=r['model'],H_CALPHAD=r['H_CALPHAD'],revised_use=r['revised_use'],
            liquid_class='QCA_RK_Panthi2024' if extra else 'baseline',H_liquid=q['H_mix_kJ_mol'] if extra else r['H_CALPHAD']))
    write('../../results/coverage157_liquid.csv',inventory)
    curv=[]
    for t in (673,1000):
        a,b,c=[float(r[f'L{t}_J_mol'])for r in read('rk.csv')]
        def second(x):
            d=2*x-1
            return (R*t/x/(1-x)-2*a-6*d*b+(2-12*d*d)*c)/1000
        low,u=min((second(i/10000),i/10000)for i in range(1,10000))
        assert low>0
        curv.append(dict(T_K=t,grid_dx=0.0001,grid_n=9999,min_Gxx_kJ_mol=low,x_Na_at_min=u,Gxx_at_half=second(.5)))
    write('curvature.csv',curv)
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1170" height="440" viewBox="0 0 1170 440">',
        '<rect width="1170" height="440" fill="#fafbf9"/>','<g font-family="Arial, sans-serif" fill="#142f43">']
    def label(x,y,s,size=14,anchor='middle',weight=400):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}">{s}</text>')
    def line(x,y,X,Y,color,width=1):
        svg.append(f'<path d="M{x} {y} L{X} {Y}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y):
        svg.append(f'<circle cx="{x}" cy="{y}" r="4.4" fill="white" stroke="#b74e25" stroke-width="2"/>')
    label(30,36,'Na–Tl при 673 К',25,'start',700)
    line(447,29,481,29,'#00777c',3)
    label(493,34,'Panthi и др. (2024), пересчёт',15,'start')
    dot(766,29)
    label(781,34,'Iwase и др. (1984), табл. 4, по ЭДС',15,'start')
    for j,(key,model,name,bot,top,ticks,pm) in enumerate([
        ('G','G_mix_kJ_mol','ΔG, кДж/моль',-14,0,[-12,-9,-6,-3,0],.40),
        ('H','H_mix_kJ_mol','ΔH, кДж/моль',-14,0,[-12,-9,-6,-3,0],1.00),
        ('S','S_mix_J_mol_K','ΔS, Дж/(моль К)',-0.3,3,[0,1,2,3],.35)]):
        left=54+383*j
        def x(u):return round(left+315*(u-.05)/.9,2)
        def y(v):return round(320-(v-bot)*217/(top-bot),2)
        label(left,81,name,17,'start',700)
        mae=fmean(abs(float(r['err_'+key]))for r in obs)
        label(left+315,81,('MAE %.3f'%mae).replace('.',','),14,'end')
        for v in ticks:
            line(left,y(v),left+315,y(v),'#d0dbe1')
            label(left-9,y(v)+5,str(v).replace('-','−'),13,'end')
        line(left,320,left+315,320,'#889ca8')
        for i in [1,3,5,7,9]:label(x(i/10),342,'0,'+str(i),13)
        label(left+157,368,'Мольная доля Na')
        seq=' '.join(f"{x(float(r['x_Na']))},{y(float(r[model]))}" for r in obs)
        svg.append(f'<polyline points="{seq}" fill="none" stroke="#00777c" stroke-width="2.7"/>')
        for r in obs:
            u=float(r['x_Na'])
            h=float(r['Iwase_'+key])
            if u==.5:
                line(x(u),y(h-pm),x(u),y(h+pm),'#b74e25',1.6)
                for v in (h-pm,h+pm):line(x(u)-5,y(v),x(u)+5,y(v),'#b74e25',1.6)
            dot(x(u),y(h))
    label(30,414,'Для x(Na) = 0,5 показаны погрешности из табл. 4. Средние абсолютные отклонения рассчитаны по девяти составам.',15,'start')
    (BASE/'iwase.svg').write_bytes(('\n'.join(svg+['</g></svg>'])+'\n').encode('utf8'))
if __name__=='__main__':main()

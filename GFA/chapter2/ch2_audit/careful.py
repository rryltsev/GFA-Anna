from check import *
f=~(((b.series=='F55')&(b.D.astype(str).isin(['0.1','0.5']))))
g=~((b.series=='HfTi_fig')&(b['at'].isin(['30/55/15','20/55/25','15/55/30'])))
h=~b.series.isin(['Y370','ZrCuAl_IT2011','Co304'])
v=[]
for n,c in [('noF55submm',f),('dropHf55duplicates',g),('threeExcluded',h),('all3',g&f&h)]:
 r=calc(b[c]);v.append(report(n,r))
j=pd.concat(v)
print(j[j.method.isin(['Gallegod','thirdd','alphad'])].round(4).to_string())
j.to_csv(p/'extra.csv',index=False)

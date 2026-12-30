"""Compare panels with fixed masks. Train translation/scale on outer shape only.
Evaluate separate inner texture with leave-annotation masks in panel coordinates."""
from round9.w08.variants import emit,D,P,np,pd
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.optimize import least_squares
def main(tight=False,extra=False):
    A=np.asarray(Image.open(D/'cu/Wu15_Fig2.jpg')).astype(float)
    B=np.asarray(Image.open(P('round8/mining/wu16_2.jpg'))).astype(float)
    assert A.shape==(1032,1367,3)and B.shape==(468,624,3)
    # Red channel suppresses dark red and yellow arrows on amber micrographs.
    # The same predeclared coordinate exclusions apply even to mismatched pairs.
    source=[A[t:u,l:r,0]for t,u in [(0,340),(346,683)]for l,r in [(0,453),(458,909),(914,1367)]]
    source.extend(A[689:,l:r,0]for l,r in [(229,684),(689,1140)])
    targets=[B[t:u,l:r,0]for t,u in [(1,232),(235,467)]for l,r in [(1,311),(313,623)]]
    out=[]
    for j,b in enumerate(targets):
        H,W=b.shape
        y,x=np.indices((H,W),dtype=float);y-=(H-1)/2;x-=(W-1)/2
        radius=np.sqrt((x/122)**2+(y/121)**2)
        train=(radius>.84)&(radius<1.19)&(abs(y)<90)&(abs(y)>7)&(abs(x)>70)
        # Exclude superimposed lettering and its immediate neighbourhood.
        test=(radius<.76)&(abs(x)>9)&((abs(x)>63)|(abs(y)>42))&(y<49)
        # Remove the left and right annotations of Wu15 2c, 2d, 2e.
        test&=~((x< -47)&(y< -18))&~((x>47)&(y< -20))
        test&=~((y>36)&(x<0))
        # A more permissive inner mask for the central dark marking.
        middle=(radius<.76)&((y>3)&(y<49)&(x> -42)&(x<63))
        for i,a in enumerate(source):
            h,w=a.shape;aa=gaussian_filter(a,1.6);bb=gaussian_filter(b,1.1)
            if not tight:
                aa=gaussian_filter(np.minimum(a,80),2)
                bb=gaussian_filter(np.minimum(b,80),1.4)
            X=x[train][::3];Y=y[train][::3];R=bb[train][::3]
            def coords(u,x,y):
                sx,sy,dx,dy=u
                return [y*sy*h/H+(h-1)/2+dy,x*sx*w/W+(w-1)/2+dx]
            def fun(u):
                return (map_coordinates(aa,coords(u,X,Y),order=1,mode='nearest')-R)
            bounds=([.945,.945,-14,-14],[1.055,1.055,14,14])if tight else ([.84,.84,-45,-55],[1.16,1.16,45,55])
            fit=least_squares(fun,[1,1,0,0],bounds=bounds,loss='soft_l1',f_scale=10,max_nfev=60)
            if extra:
                # Fit an additional translation and minor scale correction using
                # the left half (x<-18) without the central dark marking.
                train2=(x< -18)&(radius<.72)&(y> -36)&(y<56)
                X=x[train2];Y=y[train2]
                aa=gaussian_filter(a,2)-gaussian_filter(a,7)
                bb=gaussian_filter(b,1.36)-gaussian_filter(b,4.75)
                R=bb[train2]
                start=fit.x.copy();delta=np.array([.04,.04,7,8])
                def norm(p):
                    return (p-p.mean())/max(p.std(),.001)
                def f2(u):
                    z=map_coordinates(aa,coords(u,X,Y),order=1,mode='nearest')
                    return norm(z)-norm(R)
                tries=[least_squares(f2,start+[0,0,g,h],bounds=(start-delta,start+delta),max_nfev=28)
                       for g,h in [(0,0),(-3,0),(3,0),(0,4),(0,-4)]]
                fit=min(tries,key=lambda u:u.cost)
                test=(x>12)&(radius<.76)&(y> -40)&(y<51)
                middle=(x>=-9)&(x<=12)&(y>=4)&(y<=30)
            g=map_coordinates(gaussian_filter(a,.65),coords(fit.x,x,y),order=1,mode='nearest')
            texture=lambda z:gaussian_filter(z,.8)-gaussian_filter(z,3.0)
            ga,gb=texture(g),texture(b)
            cor=lambda a,b,m:np.corrcoef(a[m],b[m])[0,1]
            out.append([chr(97+j),chr(97+i),*fit.x,cor(g,b,train),test.sum(),cor(g,b,test),cor(ga,gb,test),middle.sum(),cor(ga,gb,middle)])
    a=emit('contrast' if extra else 'photos' if tight else 'aligned','Wu16 Wu15 sx sy dx dy edge_r test_n raw_r texture_r centre_n centre_r',out)
    b=a.sort_values('texture_r',ascending=False).groupby('Wu16').head(2)
    print(b[['Wu16','Wu15','edge_r','raw_r','texture_r','centre_r']].to_string(index=False))
if __name__=='__main__':main(extra=True)

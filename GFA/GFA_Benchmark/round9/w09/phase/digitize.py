"""Boundary digitization of two experimental Shaipov sections, not sample compositions."""
from pathlib import Path
import csv, math
import numpy as np
from PIL import Image
from scipy.spatial import ConvexHull
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d=Path(__file__).resolve().parent

# Coordinates (x right, y down) of open-circle endpoints, selected after overlay review.
# L/R marks points belonging to a binary edge. 's' denotes auxiliary points chosen on a visible curve.
# No black square (bulk analysis) is used. Contours are traversed clockwise in the raster.
path13={
'beta':'T 1212:331R 1187:320 1166:309 1153:308 1130:302L',
'Ta2':'888:718L 1036:722 1127:716 1268:718 1442:721R 1464:765R 1293:778 1187:777 1059:778 861:769L',
'mu':'738:982L 1024:978 1216:976 1361:978 1582:974R 1642:1083R 1550:1082s 1375:1079 1333:1078 1281:1084 1228:1088 1149:1095 1088:1096 891:1094 676:1089L',
'lambda':'564:1277L 786:1264 1057:1258 945:1291 904:1296 878:1306 855:1311 822:1317 762:1326 707:1333 664:1335 644:1342 627:1342 528:1349L',
'lambda_p':'494:1406L 542:1411s 566:1418s 576:1426 568:1439s 537:1447s 497:1451s 468:1454L',
'Ni2Ta':'1633:1306 1700:1280s 1754:1264R 1774:1308Rs 1718:1314s 1671:1313s',
'alpha':'1774:1440s 1783:1430s 1805:1423s 1846:1420Rs 1871:1465R 1814:1467s 1788:1464',
'alpha_p':'1178:1446 1200:1433 1224:1423 1260:1418 1335:1426 1423:1434 1556:1442 1624:1440 1666:1444 1720:1473 1670:1480s 1626:1486 1533:1481 1474:1482 1364:1475 1324:1471 1236:1471 1197:1463',
'alpha_pp':'640:1431 705:1415s 762:1412 875:1415 919:1414 1048:1429 1144:1443 1149:1465 1059:1468 1011:1467 912:1465 817:1466 745:1458 687:1451s',
'gamma':'C 289:1760L 416:1761 439:1763 513:1761 581:1761 696:1757 807:1752 893:1745 1008:1734 1122:1724 1231:1713 1351:1702 1476:1687 1588:1674 1674:1660 1743:1648 1954:1612R N'}
path15={
'beta':'T 1206:313R 1188:306 1174:299 1156:293 1136:291L',
'Ta2':'888:718L 1029:723 1138:717 1263:714 1442:721R 1453:753R 1282:759 1190:759 1062:761 871:747L',
'mu':'734:995L 1031:993 1231:991 1374:989 1586:985R 1640:1075R 1510:1080s 1346:1080 1327:1085 1286:1086 1244:1087 1193:1092 1090:1090 885:1094 675:1089L',
'lambda':'570:1268L 778:1274 907:1269s 964:1278 945:1284 909:1284 890:1290 853:1295 802:1303 755:1315 704:1324 663:1327 602:1337 534:1337L',
'Ni2Ta':'1650:1286 1682:1276s 1754:1265R 1774:1308Rs 1705:1301s 1668:1294s',
'alpha':'1777:1465s 1786:1450s 1811:1434s 1846:1420Rs 1871:1464R 1834:1482s 1808:1490s 1788:1490',
'alpha_p':'1279:1429 1303:1417 1370:1408 1450:1413 1521:1416 1598:1399 1619:1405 1668:1408 1681:1420s 1680:1434s 1668:1455s 1651:1470 1611:1471 1557:1471 1476:1466 1401:1461 1350:1457 1268:1444',
'alpha_pp':'488:1413L 592:1411 666:1414 764:1416 859:1417 958:1422 1006:1415 1086:1416 1169:1416 1214:1428 1214:1440 1172:1444 1096:1445 1021:1444 938:1443 852:1439 754:1441 644:1439 550:1440 473:1437L',
'gamma':'C 258:1811L 290:1821 374:1835 449:1828 518:1827 614:1818 728:1814 827:1802 940:1797 1031:1783 1194:1768 1307:1754 1457:1728 1555:1718 1679:1693 1775:1667 1964:1629R N'}
# Grid calibration from find_markers.py. Endpoints on binary edges are projected at constant Ta.
cal={13:(235.269,2090.121,1847.895,1162.625,241.570),15:(235.171,2090.135,1847.167,1162.632,241.471)}
def save(name,cols,rows):
    with (d/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow(cols.split())
        w.writerows(rows)
def polygon_area(v):
    return np.sum(v[:,0]*np.roll(v[:,1],-1)-np.roll(v[:,0],-1)*v[:,1])/2.
def cross(a,b,p):
    x,y=b-a
    u,v=p-a
    return x*v-y*u
def overlap(a,b,c,d):
    return cross(a,b,c)*cross(a,b,d)<0 and cross(c,d,a)*cross(c,d,b)<0
rows=[]; check=[]; all_segments=[]; ext=[]
for f,t,areas in ((13,1375,path13),(15,1200,path15)):
    xL,xR,y0,xT,yT=cal[f]
    img=np.array(Image.open(d/f'ShaLarge{f}.jpg').convert('L'))
    fig,ax=plt.subplots(figsize=(13,12))
    ax.imshow(img,cmap='gray',interpolation='nearest')
    for i,(phase,s) in enumerate(areas.items()):
        xy=[]
        for idx,raw in enumerate(s.split()):
            vertex=raw in ('C','N','T')
            dia=raw.rstrip('s')
            binary=dia[-1] in ('L','R')
            if vertex:
                x,y={'C':(xL,y0),'N':(xR,y0),'T':(xT,yT)}[raw]
            else:
                x,y=map(int,dia.rstrip('LR').split(':'))
            ta=(y0-y)/(y0-yT)
            ni=(x-xL-(xT-xL)*ta)/(xR-xL)
            b_offset=0
            if binary:
                target={'L':0,'R':1-ta}[dia[-1]]
                b_offset=(ni-target)*(xR-xL)
                assert abs(b_offset)<12,(f,phase,raw,b_offset)
                ni=target
            co=1-ta-ni
            v=np.array([co,ni,ta])
            assert np.min(v)>=-1e-8 and abs(sum(v)-1)<1e-8
            px=xL*co+xR*ni+xT*ta;py=y0*(1-ta)+yT*ta
            xy.append((px,py))
            mode='vertex' if vertex else 'boundary'
            detail='vertex' if vertex else 'curve' if raw.endswith('s') else 'open_circle'
            center=float(np.mean(img[int(y)-4:int(y)+5,int(x)-4:int(x)+5])) if detail=='open_circle' else ''
            if detail=='open_circle' and center<140:print('check center!',f,phase,raw,center)
            check.append([f,t,phase,idx,detail,x,y,round(b_offset,2),center])
            rows.append(['Co-Ni-Ta',t,phase,idx,*[round(float(u),10) for u in v],x,y,mode,'ShaLarge%d.jpg'%f])
        poly=np.array(xy)
        coords=np.array([r[4:7] for r in rows[-len(xy):]])
        hull=ConvexHull(poly)
        assert polygon_area(poly)>0
        assert len(set(xy))==len(xy)
        ext.append([t,phase,len(poly),*np.round(100*coords.min(axis=0),3),*np.round(100*coords.max(axis=0),3),round(polygon_area(poly)/((y0-yT)*(xR-xL)/2)*100,4),round(hull.volume/polygon_area(poly),4)])
        for k,pt in enumerate(poly):
            all_segments.append((t,phase,k,poly[k-1],pt))
        color=plt.cm.tab10(i)
        ax.fill(poly[:,0],poly[:,1],alpha=.35,facecolor=color)
        ax.plot(*np.vstack((poly,poly[:1])).T,'o-',color=color,ms=3,lw=1.2,label=phase)
    ax.set_xlim(170,2160);ax.set_ylim(1885,190);ax.legend(loc='upper right')
    ax.set_title(f'Co–Ni–Ta, {t} K. Shaipov et al. (2017), Fig. {f}. Coloured outlines from digitized boundaries.')
    fig.tight_layout();fig.savefig(d/f'overlay{f}.png',dpi=105);plt.close(fig)
for i,(t,p,k,a,b) in enumerate(all_segments):
    for u,q,l,c,e in all_segments[i+1:]:
        if t==u and overlap(a,b,c,e):raise ValueError((t,p,k,q,l,a,b,c,e))
save('polygons.csv','system T_K phase index xCo xNi xTa x_px y_px kind source',rows)
save('digitization.csv','figure T_K phase index detail x_px y_px edge_dx_px mean_gray_center9',check)
save('limits.csv','T_K phase n xCo_min xNi_min xTa_min xCo_max xNi_max xTa_max total_area_pct hull_ratio',ext)
print(len(rows),'nodes in',len(ext),'polygons. No crossing boundaries.')

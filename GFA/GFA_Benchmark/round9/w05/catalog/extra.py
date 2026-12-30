from round9.w05.catalog.retrieve import *
filters.extend(['"glassy alloys" OR "amorphous metallic alloys" OR "amorphous metal" OR "bulk glassy alloys" OR "metallic glass-forming"', 
'"amorphous alloys" OR "amorphous alloy" OR "bulk glass formation" OR "BMGs" OR "critical casting diameter"',
'"金属ガラス" OR "バルク金属ガラス" OR "非晶态合金" OR "大块非晶" OR "块体非晶合金" OR "非晶形成" OR "玻璃形成能力" OR "金屬玻璃" OR "非晶質合金" OR "비정질 합금" OR "벌크 비정질" OR "金属玻璃形成"'])
def init():
 x={'zen'+str(i)+'.json':('https://zenodo.org/api/records/'+str(i),0,'')for i in [15631688,13863768,24476151]}
 x.update({'mdy.html':('https://data.mendeley.com/datasets/t4bf9fb9hd/1',0,''),
 'mdy.json':('https://data.mendeley.com/public-api/datasets/t4bf9fb9hd/files?folder_id=root&version=1',0,'')})
 for i in range(4,7):
  n,u=datacite(i,1);x[n]=(u,0,'')
 get(x)
if __name__=='__main__':init()

from round9.catalog.trees import *
from urllib.parse import quote
def targets9():
    res=[]
    for t in listing():
        i=t['id'];n=t['path'].split('/')[-1]
        if (i in [1,3,8,11,15,16,17,18,21] and n.lower()=='readme.md') or \
           (i==1 and n.startswith('BMG_PCA')) or (i in [3,18,16] and n.endswith('.xlsx')) or \
           (i==8 and n in ['train_data.csv','test_data.csv']) or (i in [11,17] and n.endswith('.csv')) or \
           (i==15 and n in ['dataset_01.csv','reg_train.csv','reg_test.csv']) or \
           (i==21 and n in ['features_IrNiTa.csv','features_trainset_all.csv']):
            target='r%02d_'%i+re.sub('[^a-zA-Z0-9_.-]+','_',n)
            res.append((target,f"https://raw.githubusercontent.com/{t['repo']}/{t['branch']}/{quote(t['path'])}"))
    for f in folder.glob('acssupp*.json'):
        for t in read(f)['files']:
            if t['name'].endswith('.xlsx'):res.append((t['name'],t['download_url']))
    return res
if __name__=='__main__':parallel(targets9())

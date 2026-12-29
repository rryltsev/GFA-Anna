"""Nested R9 learning-size controls. No test measurements are used to choose training rows."""
import csv,random
from pathlib import Path
STATES=(20261228,20261229,20261230)
REPS=tuple(range(20261701,20261721))
REPEATED=('strict41','strict35','blocked35','keep_Cu35')
FIXED=('strict','blocked','drop_Cu35','drop_La35','clip_Cu41')
def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def protocol(root,cu,la):
    for r in read(root/'seeds/splits.csv'):
        f=r['fold']
        a,b=sorted(r['train_ids'].split()),r['test_ids'].split()
        if len(a)!=int(r['n_train']) or len(b)!=int(r['n_test']) or set(a)&set(b):raise ValueError(f)
        if f=='blocked':
            if len(a)!=41 or len(cu)!=6 or len(la)!=6 or cu&la or not (cu|la)<=set(a):raise ValueError('groups')
            yield 'blocked',0,f,a,b
            yield 'drop_Cu35',0,f,sorted(set(a)-cu),b
            yield 'drop_La35',0,f,sorted(set(a)-la),b
            yield 'clip_Cu41',0,f,a,b
            for seed in REPS:
                order=random.Random(seed).sample(a,len(a))
                yield 'blocked35',seed,f,sorted(order[:35]),b
                # Six omissions among non-Cu rows only. Maximally overlap the random-35 omissions.
                omit=[i for i in reversed(order) if i not in cu][:6]
                yield 'keep_Cu35',seed,f,sorted(set(a)-set(omit)),b
        else:
            yield 'strict',0,f,a,b
            for seed in REPS:
                order=random.Random(seed).sample(a,len(a))
                yield 'strict41',seed,f,sorted(order[:41]),b
                yield 'strict35',seed,f,sorted(order[:35]),b

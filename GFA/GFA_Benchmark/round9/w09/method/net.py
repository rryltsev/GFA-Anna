"""Public documents for alternative casting routes. Tested offline by audit.py."""
from round9.w07.eutectic import collect as c
from round9.w08.cross.index import table
from pathlib import Path
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor
import json,csv,sys,re
D=Path('round9/w09/method')
def get(n,u):
    c.D=D
    return c.get(n,u)
def pending():
    return [v['publication']for v in table('next')if v['route']!='Fe/Co']
def paper(k):
    no,s=k
    if no[:2]=='CN':s='zh'
    return get(no+'.html','https://patents.google.com/patent/'+no+'/'+s)
if __name__=='__main__':
    c.D=D
    if '--pat'in sys.argv:
        with ThreadPoolExecutor(2)as pool:list(pool.map(paper,[(n,'en')for n in (sys.argv[2:]or pending())]))
    if '--pdf'in sys.argv:
        for n in sys.argv[2:]:c.pdf(n)
    if '--web'in sys.argv:
        for name,u in zip(sys.argv[2::2],sys.argv[3::2]):get(name,u)

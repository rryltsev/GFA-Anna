from round9.w06.minor.fetch import *
from xml.etree import ElementTree as ET
def fields(p):
    raw=p.read_bytes()
    # Preserve the original locally. The source contains NUL padding in its abstract.
    root=ET.fromstring(raw.replace(b'\x00',b''))
    tags={t.tag.split('}')[-1]:t.text for t in root.iter()if t.tag.split('}')[-1]in ['objIdentifier','title','pid']}
    return tags['title'],tags['pid'].lower(),tags['objIdentifier']
def main():
    url='https://api.openaire.eu/search/publications?'+urlencode({'title':'"bulk amorphous alloys"','format':'xml','size':1,'page':296})
    p=get('record296.xml',url)
    if p:
        print(fields(p))
if __name__=='__main__':main()

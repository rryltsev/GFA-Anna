"""Prove reproducibility of all local csv outputs against the checked frozen sources."""
from light_tools import *
import subprocess

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def audit():
 csv0={p:digest(p)for p in P().glob('*.csv')}
 commands=['inventory.py','scan.py','ratio.py','check.py','delta.py','controls.py']
 for cmd in commands:
  out=subprocess.run([sys.executable,'-B',cmd],capture_output=True)
  if out.returncode:print(out.stderr.decode('utf8','replace'))
  out.check_returncode()
 assert csv0=={p:digest(p)for p in P().glob('*.csv')}
 links=re.findall(r'\]\((.*?)\)', text('notes.md'))
 assert len(rows('pdf_audit.csv'))==33
 assert len(rows('reserve.csv'))==2
 assert len(rows('ir_crosscheck.csv'))==7
 assert len(rows('w11_delta.csv'))==1098
 assert len({r['publication']for r in rows('pdf_audit.csv')}-{r['publication']for r in rows('registry.csv')})==29
 manifest={p.name:digest(p)for p in sorted(P().glob('*')) if p.is_file() and p.name!='validation.json'}
 details=dict(time=datetime.now(timezone.utc).isoformat(),commands=commands,match_all_csv=True,table_count=len(csv0),markdown_links=len(links),sha256=manifest)
 P('validation.json').write_text(json.dumps(details,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')
 assert all(l.startswith('https://') or P(l).exists()for l in links)
 print('confirmed',len(csv0),'tables and',len(links),'Markdown links, hashed',len(manifest),'files')
if __name__=='__main__':audit()

"""Read-only rerun, writing tables to in-memory streams and matching every result.
Use python -B verify.py. All imports resolve locally, no HTTP or model training.
"""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[2]/'local_lib'))
sys.path.insert(0,str(here))
import independent as I
import compare as C
import afterlock
from unittest.mock import patch
import csv,json,io
if not __debug__:raise RuntimeError('Do not use -O. Assertions are necessary.')
checked=set()
def validate_save(name,lines):
 path=here/name
 lines=list(lines)
 stream=io.StringIO(newline='')
 writer=csv.DictWriter(stream,fieldnames=list(lines[0]))
 writer.writeheader()
 writer.writerows(lines)
 assert path.read_bytes()==stream.getvalue().encode('utf-8-sig'),path
 checked.add(name)
def validate_json(name,content):
 path=here/name
 assert json.loads(path.read_bytes())==json.loads(json.dumps(content,default=str)),path
 checked.add(name)
def check():
 checked.clear()
 with patch.object(I,'write',validate_save),patch.object(C,'write',validate_save),patch.object(I,'dump',validate_json),patch.object(C,'dump',validate_json):
  C.audit()
 assert len(checked)==14,sorted(checked)
 assert not any(m=='gfa_bench'or m.startswith('gfa_bench.')for m in sys.modules)
 afterlock.check(False)
 print('PASS R8: %d result files matched without rewriting. Post-lock evidence verified separately.'%len(checked))
if __name__=='__main__':check()

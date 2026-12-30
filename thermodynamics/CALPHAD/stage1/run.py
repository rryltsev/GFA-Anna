from pathlib import Path
import subprocess,sys,os
os.chdir(Path(__file__).resolve().parent)
for f in ('new','verify','figures','viewer'):
 subprocess.run([sys.executable,f+'.py'],check=True)
print('OK')

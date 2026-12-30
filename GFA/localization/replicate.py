"""Чистый запуск без переноса готовых корней, полей, прогнозов или метрик."""
from pathlib import Path
import os, sys, tempfile, subprocess, shutil, json, hashlib
base=Path(__file__).resolve().parent
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    sources=list(json.loads((base/'protocol.json').read_text(encoding='utf8'))['inputs_sha256'])
    sources+=['protocol.json','run.py','common.py','prepare.py','root_search.py','predict.py',
              'audit.py','evaluate.py','figures.py','independent.py','verify_results.py']
    # Выходной каталог новый. После сравнения удаляется только временная копия.
    with tempfile.TemporaryDirectory(prefix='gfa-recheck-') as tmp:
        dest=Path(tmp)
        for name in sources:
            (dest/name).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(base/name,dest/name)
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',MPLCONFIGDIR=str(dest/'.mpl'))
        def launch(*args):
            result=subprocess.run([sys.executable,*args],cwd=dest,env=env,check=True,
                               encoding='utf8',stdout=subprocess.PIPE)
            print(result.stdout.strip(),flush=True)
            return result.stdout.strip()
        checks=launch('check.py','--mdf','cache/mdf.parquet')
        output=launch('run.py','all')
        repeats=launch('run.py','evaluate')
        independent=launch('verify_results.py')
        generated=sorted(p.name for p in dest.iterdir() if p.is_file() and p.name not in sources)
        assert {'metrics.csv','roots.csv','predictions.csv','scores.csv','maps.npz'}<=set(generated)
        results={name:{'original':sha(base/name),'clean':sha(dest/name)} for name in generated}
        failed=[name for name,pair in results.items() if pair['original']!=pair['clean']]
        repeated=repeats.strip().endswith(results['metrics.csv']['clean']) and repeats in output
        assert repeated and not failed,(repeated,failed)
        report=dict(checks=checks,run_all=output,reevaluate=repeats,verification=independent,
                    identical=len(results),differences=failed,hashes=results)
        (Path.cwd()/'reproduction.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',
                                                   encoding='utf8',newline='\n')
        print('Identical files:',len(results))
if __name__=='__main__':
    main()

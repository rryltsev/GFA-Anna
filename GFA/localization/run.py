"""Запуск из распакованного каталога. См. REPRODUCE.md."""
import os, argparse
from common import BASE

def main():
    os.chdir(BASE)
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=['predict','evaluate','all'])
    args=ap.parse_args()
    if args.stage in ('predict','all'):
        from prepare import register
        register()
        from predict import compute
        compute()
    if args.stage in ('evaluate','all'):
        from evaluate import evaluate
        evaluate()
        from figures import plot
        plot()

if __name__=='__main__':
    main()

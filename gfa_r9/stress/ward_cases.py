"""Local LIT04 run on all R9 stress folds with the published matched driver."""
import sys,argparse
from panels import HERE,Path,folds

def run(root,out):
    if not __debug__:raise ValueError('Enable assertions')
    if out.exists():raise FileExistsError(out)
    sys.path.insert(0,str(root.resolve()/'matched'))
    import ward
    initial=ward.protocol
    def protocol(root,cu,la):
        for item in initial(root,cu,la):
            if item[0] in ('strict','blocked'):yield item
        for case,s,tr,te in folds(root):
            if case!='all':yield case,0,s,sorted(tr),sorted(te)
    try:
        ward.protocol=protocol
        ward.run(root,out,False)
    finally:ward.protocol=initial

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=HERE.parent)
    ap.add_argument('--out',type=Path,required=True)
    run(**vars(ap.parse_args()))

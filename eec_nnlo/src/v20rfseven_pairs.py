"""Check the transformed angular derivative map and process the native pair queue."""
import sys,time
from v20rfseven_guard import install,memory
def main(selection=None,cols=None,show=True,limited=False,pack=5,mode='source',verify=True):
    install()
    if limited:
        while memory()<=6:time.sleep(12)
    from v20rfseven_vector import runset,get,info
    from v20rfseven_prod import Plan,Raw,reduce_pair,compare
    if verify:
        for branch,name,c in (('direct','e04_j13',0),('direct','e24_j13',0)):
            w=info(branch)['groups'][name]
            R=Raw(tuple(w['p']),tuple(w['K']))
            X=get(branch,name)[1][c]
            p=Plan(R)
            compare(reduce_pair(R,X),p.expression(X),True)
    if selection is None:
        selection=('e04_j13','e24_j13','e24_j12_13','e04_j12_13','e24_j12','e24_j7','e24_j3','e24_jnone')
    runset(('native',),selection,cols=cols,show=show,limit=limited,pack=pack,mode=mode)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--only',nargs='+')
    p.add_argument('--cols',nargs='+',type=int)
    p.add_argument('--pack',type=int,default=5)
    p.add_argument('--limit',action='store_true')
    p.add_argument('--mode',default='source')
    a=p.parse_args()
    main(a.only,a.cols,limited=a.limit,pack=a.pack,mode=a.mode)

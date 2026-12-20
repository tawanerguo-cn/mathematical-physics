"""Three leading color tensors on the (7,13,15) family in a common period basis."""
from v20endFAJ7core import table
from v20endFApoleang import raw,clean,zero0,b,results,Q
from v20endFApoly import evaluate4
from v20endFAassemble import vertical,runh,formwords,exact
from collections import defaultdict
import gc

def previous(c,t):
    if c:return ()
    return (60,62)if t>=2 else (60,)
def projected(c,t):
    table()
    V=defaultdict(zero0)
    for idx in (60,62,63,762):
        if idx in previous(c,t):continue
        A=raw(idx,c,t)
        if t==3:
            for col,ratio in ((1,Q(-3,2)),(2,Q(1,2))):
                B=raw(idx,col,t)
                assert A.keys()==B.keys() and not any(B[k]-v*ratio for k,v in A.items())
        for k,v in A.items():
            V[k]+=v if idx==762 else (4+7*b)*v
    return clean(V)
def run(c,t,only=None):
    assert t!=3 or c==0
    key=(763,t,c)
    for name,op in (('pole',evaluate4),('vert',vertical),('hor',runh),('word',formwords),('poleexact',exact)):
        if only and name not in only:continue
        path=results/f'v20endFA{name}_763_{t}_{c}.json'
        if path.exists():continue
        print('begin',name,key,flush=True)
        if name=='pole':op(*key,supplied=projected(c,t))
        else:op(*key)
        gc.collect()
if __name__=='__main__':
    import sys
    action=None
    for arg in sys.argv[1:]:
        if arg.startswith('--'):action=arg[2:].split(',')
        else:run(*map(int,arg.split(',')),only=action)

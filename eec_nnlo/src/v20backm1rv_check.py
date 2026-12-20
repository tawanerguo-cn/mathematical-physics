"""Standalone ordinary T4 and Fff bubble checks for n=0, m=1."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_moment import *
from math import factorial
import json

def run(name,fun,k):
    D=value(canonical(terms(fun())),k)
    obj=dict(scope='n=0,m=1 bare '+name,terms=[[c,p,str(w)]for (c,p),w in D.items()])
    (results/('v20backm1rv_'+name+'.json')).write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return D
def treecheck(D):
    import v20backuv as U
    A=U.table(0,tree=True)
    for c in (0,1,2):
        weights=[(1,0,0,1),(0,1,0,s.Rational(-1,2)),(0,0,1,0)][c]
        for p in (-3,-2):
            v=0
            for (r,col,j,l),a in A.items():
                if r-j!=p or j>3:continue
                w=weights[U.RAW.index(col)]
                assert not l or l<4
                v+=w*s.Rational(str(a[1]))*BASIS[l]*s.Rational((-2)**(3-j),factorial(3-j))
            assert s.expand(-6*v-D.get((c,p),0))==0,(c,p,-6*v,D.get((c,p),0))
if __name__=='__main__':
    run('Fff',bubbles,0)
    treecheck(run('UV',tree,1))

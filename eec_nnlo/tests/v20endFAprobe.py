"""Insert the absent 012 numerator into a one-triple reference integral."""
from v20endFApoleang import *
from v20endFApolered import reduce4
from v20endFAvert import run as runv
from v20endFAhor import runh
from v20endFAword import formwords
from v20endFApoleexact import run as evaluate
from v20treecalc import evaltree
from v20star import Star
import sys

def probe(case):
    idx=660+case
    D=[0]*5
    D[1+3*case]=-1
    X=(0,0,0,-1)
    original=(0,X,tuple(D),Q(1),idx)
    p=(1+3*case,)
    ref=evaltree(((13,15),p,()),4,show=False,data=[original],kind=Star)
    print('reference',ref,flush=True)
    T=[]
    for i,j,h1 in ((0,1,-1),(0,2,0),(1,2,2)):
        Y=list(X)
        Y[i]+=1
        Y[j]+=1
        DD=D.copy()
        if h1>=0:DD[h1]+=1
        T.append([4,0,Y,DD,1,1])
    groups()[idx]=[7,13,15],[],T
    return idx,ref
if __name__=='__main__':
    for case in map(int,sys.argv[1:]):
        idx,ref=probe(case)
        reduce4(idx,case,show=True)
        runv(idx,case)
        runh(idx,case)
        formwords(idx,case)
        V=evaluate(idx,case)
        print('delta',[sy.expand(z-sy.sympify(ref['b'].get(str(j),'0')))for j,z in zip(range(-7,2),V)])

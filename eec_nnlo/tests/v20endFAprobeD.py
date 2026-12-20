"""Insert A in a lower topology carrying D02 and the outer T pole."""
from v20endFApoleang import groups,Q
from v20endFApoly import evaluate4
from v20endFAvert import run
from v20endFAhor import runh
from v20endFAword import formwords
from v20endFApoleexact import run as exact
from v20treecalc import evaltree
from v20star import Star
from v20fraction import FractionChart
import sympy as sy
def probe(case,X=(0,0,0,-1),k=1):
    idx=770+case
    D=[-1,0,0,0,0]
    D[1+3*case]=-1
    key=((13,)+(15,)*k,(0,1+3*case),())
    v=evaltree(key,0,data=[(0,X,tuple(D),Q(1),0)],kind=FractionChart if case else Star)
    print('reference',v['b'],flush=True)
    V=[]
    for i,j,m in ((0,1,-1),(0,2,0),(1,2,2)):
        Y=list(X)
        Y[i]+=1
        Y[j]+=1
        delta=D.copy()
        if m>=0:delta[m]+=1
        V.append((0,0,Y,delta,1,1))
    groups()[idx]=[7,13]+[15]*k,[],V
    evaluate4(idx,case,0)
    run(idx,case,0)
    runh(idx,case,0)
    formwords(idx,case,0)
    Y=exact(idx,case,0)
    delta=[sy.expand(y-sy.sympify(v['b'].get(str(n),'0')))for y,n in zip(Y,range(-7,2))]
    print('delta',delta,flush=True)
    assert not any(delta)
if __name__=='__main__':
    import sys
    for t in sys.argv[1:]:probe(int(t))

"""Independent dimensional-pole checks, not an input to the RR recurrence."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
from v20rlog import source,COLORS,read,weights
from math import factorial
from v20rpair_sum import results
from collections import defaultdict
import sympy as s
import json,sys
def run(N=4):
    n=N-3
    key=f'rpair_pole{N}'
    if not (results/f'v20{key}.json').exists():key+='_partial'
    R=read(key)
    assert R['complete']==(not R['missing'])
    V=R['powers'][str(N)]
    C=defaultdict(lambda:s.S.Zero)
    for T in (f'r01_next{n}_poles',f'r10_n{n}_poles'):
        G=read(T)
        assert G['n']==n
        for c,j,d,k,x in G['terms']:
            assert n==j and not d and k<=-2
            C[c,k]+=s.sympify(x)
    checks=0;D={}
    for c in COLORS:
        if c not in V:
            assert c in R['missing']
            continue
        for k,x in V[c]['Z'].items():C[c,int(k)]+=s.sympify(x)
        W=source(n)
        H=None
        for t in range(-6,-1):
            def g(j):
                return s.expand(W.get((c,t+j,j),0)*factorial(j)+C[c,t]*2**j)
            outer3=(g(0)-g(1))/2
            outer1=-g(0)-outer3
            for j in range(2,-t+1):
                value=s.expand((outer1+3**j*outer3+g(j))/factorial(j))
                if (t,j)==(-2,2):H=value
                else:
                    assert not value,(c,t,j,value)
                    checks+=1
        assert H is not None
        D[c]={'middle_b-2':s.expand(C[c,-2]),'log2':H}
    data={'N':N,'n':n,'checks':checks,'colours':D}
    if R['complete']:
        w=s.expand(sum(D[c]['log2']*a for c,a in zip(COLORS,weights)))
        data.update(nf5=w,nf5_numeric=s.N(w,30))
    else:
        data.update(missing=R['missing'])
    print('cross',data)
    suffix='' if R['complete'] else '_partial'
    (results/f'v20rpair_high{N}{suffix}.json').write_text(json.dumps(data,default=str,indent=2)+'\n',encoding='utf8')
    return data
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 4)

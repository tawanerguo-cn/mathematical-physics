"""Common transverse dilation at r=x2=0, from a monomial to a W regulator."""
import sympy as sy
from v20endFAres import resonant
from v20endFAcollect import vector,read,sumv,results,groups
from v20jetr import ring
from v20rayform import Mat,Set,add,eye,Q
from v20treecalc import action,mzv
from v20jetone_exact import mult
from v20jetdbl_stage import gamma_ratio
import json

def density(c,indices=(60,62,63)):
    R,S=ring().gens()[:2]
    D={}
    for f,n in ((R,4),(S,2),(1+R,-2),(1+S,0),(1+R+S,-8)):
        add(D,f,eye(1),n)
    K=Set(D)
    A={}
    for idx in indices:
        I,J,T=groups()[idx]
        k=I.count(15)
        for col,j,x,d,n,q in resonant(c,idx):
            e=d[0]
            p,u=K.product(((R,x[1]+2+e),(S,x[3]-k),(1+R,-1-k-e),(1+S,-len(J)),(1+R+S,-5)))
            if u not in A:A[u]=Mat(7,1)
            A[u][j,0]+=p*Q(n,q)*(-1)**(e%2)
    return D,{k:v for k,v in A.items()if v}
def integral(c,indices=(60,62,63),order=(0,1)):
    D,A=density(c,indices)
    pref=mult(gamma_ratio((-1,-2),(),6),[4*(-1)**j for j in range(7)])
    return dict(zip(range(-5,2),mult(pref,action(D,A,order,mzv(6),6))))
def compile(c):
    W=integral(c)
    verify=integral(c,order=(1,0))
    assert W==verify
    print(c,'W',W,flush=True)
    F=vector(read(f'v20endFApoleexact_781_1_{c}.json'))
    T=sumv(F,W)
    print(c,'total',T,flush=True)
    data=dict(scope='Diagnostic only. Nonnegative d12 powers, no descendants. Use v20endFAcollect for the full correction.',
              color=c,W=W,log=F,b=T)
    (results/f'v20endFAres_{c}.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
    return T
if __name__=='__main__':
    import sys
    for c in map(int,sys.argv[1:]):compile(c)

"""Cross-check both complete integrations with the same Schwinger moments."""
from v20jetF13_shared import *
from v20jetF13 import S,ctx,wfactor,blank,clean
from v20jetF13_red import systems,reduce_once
from v20jetF13_simplify import collect
import v20jetF13_orth as P

def controls():
    # y0*y1 prod yi^(b+Xi) C01^(-3b) (y0+y1)^t W_m(z).
    tests=[(0,0,0,0,0,0),(-1,-1,-1,-1,0,2),(1,2,-1,0,1,1),
           (0,-1,1,2,-1,-1),(-1,1,0,-1,-1,3),(-2,-2,-1,-1,0,1)]
    U=defaultdict(blank)
    V=defaultdict(blank)
    for key in tests:
        i,j,k,l,t,m=key
        for (c,v,w),a in wfactor(m).items():
            y=4+i+j+l+t+v
            K=4+i+j+k+t+v,y,0,l,0,-3-j-l-t-v-w,w,k,0,-3-i-k-t,t
            U[key,4*c,K]+=a*(-1)**(y%2)
            X=1+k+l
            V[key,c,(1+j+v,w,t,X,1+i)]+=a*(-1)**((X+w)%2)
    for i,M in enumerate(systems()):
        U=reduce_once(i,M,clean(U))
        if i<2:U=collect(U,(7,3)[i])
    for i,M in enumerate(P.systems()):
        V=P.reduce_once(i,M,clean(V))
    return tests,U,V

def run():
    ctx.cap=8
    tests,U,V=controls()
    R=transport13(periods(N))
    sums=defaultdict(lambda:[O]*(N+1))
    for (key,index,K),v in U.items():
        a,c=divmod(index,128)
        for j in range(N+1):
            for k in range(j+1):sums[key][j]+=R[a][k][c]*v[j-k]
    A,B=P.systems()[1]
    vec=s.Matrix([0,0,-s.Rational(2,3),-s.Rational(1,9),s.Rational(1,3),s.Rational(1,18)])
    D=P.horizontal(B,A,[t*vec for t in P.beta(4,2)],6)
    T=[(A.inv()*B*v).col_join(-v) for v in D]
    refs=defaultdict(lambda:P.zero)
    for (key,j,K),v in V.items():
        p,r=key[2]+1,key[3]+1
        L=[s.Rational(str(v[i])) for i in range(7)]
        refs[key]=P.cadd(refs[key],P.cmul(L,P.beta_series((p,1),(r,1)),[z[j] for z in T]))
    for key in tests:
        for j,x in enumerate(refs[key]):
            assert encode(x)==sums[key][j],(key,j,x,decode(sums[key][j]))
    print('exact Schwinger controls',len(tests))
    return dict(weight=N,moments=tests,coefficients=len(tests)*(N+1),exact=True,
                values=[[str(x) for x in refs[k]] for k in tests])
if __name__=='__main__':
    (results/'v20jetF13_path.json').write_text(json.dumps(run(),indent=1)+'\n',encoding='utf8')

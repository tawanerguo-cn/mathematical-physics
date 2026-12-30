"""Single energetic u leg B of the RR m=5 branch, before the low transverse integral."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20input import results,getlines
from itertools import combinations
from collections import Counter,defaultdict
from flint import fmpq as Q,fmpq_poly as P,fmpq_mpoly_ctx as C
from math import prod
import json

label='DacqpgACBJKEFLZ'
m={3:(0,''),5:(-1,''),9:(0,'q'),17:(0,'p'),6:(1,'D'),10:(0,'a'),18:(0,'c'),
   12:(-1,'a'),20:(-1,'c'),24:(0,'g'),7:(-1,''),11:(0,'J'),19:(0,'K'),13:(-1,'A'),
   21:(-1,'C'),14:(-1,'a'),22:(-1,'c'),25:(0,'E'),26:(0,'F'),28:(-1,'B'),
   15:(-1,'A'),23:(-1,'C'),27:(0,'L'),29:(-1,'Z'),30:(-1,'B')}
def vector(M):
    j,s=m[M];return (j,)+tuple(s.count(c)for c in label)
def rows():
    ids=defaultdict(list)
    for M,N,H,z,ex,arms in json.loads((results/'v20backfan_patterns_RR.json').read_text()):
        if M==5 and N==0 and H[1:3]==[-1,0]:
            for i,j,p in arms:ids[i].append((j,p))
    for i,(e,R)in enumerate(getlines('RR')):
        for j,p in ids[i]:
            def shift(v):return sum(1<<p.index(k)for k in range(5)if v>>k&1)
            den=list(map(sum,zip(*(vector(shift(l))for l in e))))
            edges=[vector(shift((1<<u)+(1<<v)))for u,v in combinations(range(5),2)]
            for c,k,z,n,f in R:
                powers=tuple(map(int,z))
                delta=sum(t*r[0]for r,t in zip(edges,powers))-den[0]
                assert delta>=-3,(i,j,e,delta)
                if delta!=-3:continue
                vec=tuple(sum(t*r[u]for r,t in zip(edges,powers))-den[u]for u in range(1,len(den)))
                assert vec[0]>=-1
                if vec[0]!=-1:continue
                yield c,k,vec[1:],Q(n,f)

def run():
    L=C.get(('a','c','q','p','g'))
    a,c,q,p,g=L.gens()
    V=[a,c,q,p,g,1+a,1+c,a+c,1+a+q,1+c+p,q+p+g,a+c+g,1+a+c+q+p+g,1+a+c]
    assert len(label)==len(V)+1
    Z=defaultdict(lambda:P([0]))
    for col,k,key,w in rows():Z[col,key]+=P([0]*k+[w])
    print('count',len(Z),flush=True)
    S=defaultdict(lambda:L.constant(0))
    base=[min(0,min(j))for j in zip(*(v for c,v in Z))]
    for (col,v),W in Z.items():
        if not W:continue
        fac=prod((z**(e-l)for z,e,l in zip(V,v,base)),start=L.constant(1))
        for k,w in enumerate(W):
            if w:S[col,k]+=w*fac
    print('pre',[(t,len(f))for t,f in S.items()],flush=True)
    den=prod(z**(-l)for z,l in zip(V,base))
    Zp=[c,a,p,q,g,1+c,1+a,a+c,1+c+p,1+a+q,q+p+g,a+c+g,1+a+c+q+p+g,1+a+c]
    den2=prod(z**(-l)for z,l in zip(Zp,base))
    norm=den.gcd(den2)
    l=den2//norm;r=den//norm
    full=den*l
    print('base',base,flush=True)
    out=[]
    for key,f in sorted(S.items()):
        num=f*l+r*f.compose(c,a,p,q,g)
        if not num:continue
        g0=num.gcd(full);A=num//g0;B=full//g0
        extra=None
        if not B.compose(a,c,-1-a,p,g):
            X=A.compose(a,c,-1-a,p,g)
            Y=(B//(1+a+q)).compose(a,c,-1-a,p,g)
            rat=X.gcd(Y)
            print(key,(X//rat).factor(),(Y//rat).factor(),flush=True)
            assert key in ((2,0),(2,1))
            assert 2*(1+a)*X==c*Y
            extra=[str(X//rat),str(Y//rat)]
            J=1+a+q;K=1+c+p
            div=2*(1+a)*(1+c)*J*K
            remainder=A*div-B*(c*(1+c)*K+a*(1+a)*J)
            total=B*div
            factor=remainder.gcd(total)
            total=total//factor
        else:total=B
        # The remaining rational terms are separately homogeneous in q,p,g.
        degrees={sum(m[2:])for m,w in total.terms()}
        assert len(degrees)==1
        out.append([key,len(A),str(B),extra,int(next(iter(degrees)))])
    (results/'v20backfan_fiveB.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':run()

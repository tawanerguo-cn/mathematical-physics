"""Back-to-back RV m=2, two hard longitudinal coordinates x,y."""
from v20rfguard import guard
if __name__=='__main__':guard(870)
from v20backm4_chart import relabel,K,Counter,defaultdict,results,json
from v20backfan_faces import data
from functools import cache
from v20r00_chart import order,ring,facts
from itertools import combinations
import time

@cache
def families():
    w=json.loads((results/'v20backfan_patterns_RV.json').read_text())
    raw=data('RV')
    out=[]
    for m,n,H,c,ex,arms in w:
        if m!=2:continue
        kind='D' if H[2]else'T'
        for i,j,p in arms:
            e,M,V,u,s,a=raw[i]
            assert not any(V[j][-len(M):])
            N=tuple(relabel(p,x)for x in M)
            E=tuple(sorted(relabel(p,x)for x in e))
            out.append((i,j,kind,n,tuple(p),N,E))
    assert len(out)==1995
    return sorted(out)

def key(kind,N,E):
    def opt():
        for r in range(2):
            M=tuple(q^N[-1]for q in reversed(N))if r else N
            for sw in range(2):
                p=(sw*int(kind=='D'),1-sw*int(kind=='D'),2+sw,3-sw)
                A=tuple(relabel(p,q)for q in M)
                yield A,r,sw
    A,r,sw=min(opt())
    return (kind,A),r,sw

@cache
def init(kind,N,piv,angle=0):
    one=ring().constant(1)
    x,y,*u=ring().gens()
    z=[one if i==piv else u.pop(0)for i in range(len(N))]
    G=1+x+y
    if kind=='D':
        m={3:one,5:x,6:0,9:0,10:y,12:x*y}
        P=[x,y,1+x,1+y]
    else:
        m={3:one,5:x,6:0,9:y,10:0,12:0}
        P=[x,y,1+x,1+y,x+y,G]
        if angle:
            q=u[0]
            if angle==1:P.extend([q,1+q,y+(x+y)*(1+x)*q])
            else:P.extend([q,1+q,x+(x+y)*(1+y)*q])
    F=0
    for i,j in combinations(range(len(N)),2):
        v=N[i]^N[j]
        F+=z[i]*z[j]*sum(m[b]for b in K if v&b==b)
    assert F
    return P+[sum(z),F]

def plan(kind,N,angle=0):
    n=len(N)+1+int(bool(angle))
    ans=[]
    for p in range(len(N)):
        P=init(kind,N,p,angle)
        L=frozenset(t for A in P for t,j in facts(A)if len(t)>1)
        O=order(L,tuple(range(n)),False,True)
        if O:
            path,cost=O
            ans.append((__import__('math').prod(cost),cost,path,p))
    return min(ans)if ans else None

def atlas():
    T=defaultdict(Counter)
    for i,j,kind,n,p,N,E in families():
        k,r,sw=key(kind,N,E)
        T[k][0]+=1
        if kind=='T'and 14 in E:
            if 6 in E:T[k][1+sw]+=1
            if 10 in E:T[k][2-sw]+=1
    t=time.monotonic();C=Counter();o=[]
    for (kind,N),angles in sorted(T.items(),key=lambda a:len(a[0][1])):
        for g,num in angles.items():
            a=plan(kind,N,g)
            C[kind,g>0,bool(a)]+=num
            o.append((kind,N,g,num,a))
            if not a:print('miss',kind,N,g,num,flush=True)
        if len(o)%40==0:print(len(o),C,round(time.monotonic()-t,2),flush=True)
    (results/'v20backr2_atlas.json').write_text(json.dumps(o,separators=(',',':'))+'\n',encoding='utf8')
    print(len(o),C,round(time.monotonic()-t,2))
if __name__=='__main__':atlas()

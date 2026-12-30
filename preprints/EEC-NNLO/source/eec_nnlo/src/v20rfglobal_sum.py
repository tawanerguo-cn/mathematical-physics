"""Positive projective substitutions for a unit alphabet."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rfglobal_tree import *
g=ring().gens()
def combine(K,i,j):
    # x_i=R/(1+v), x_j=Rv/(1+v)
    W=[1+g[j]]
    for f in K:
        m=max(e[i]+e[j]for e,c in f)
        if not m:W.append(pp(f));continue
        H=ring().constant(0)
        for e,c in f:
            e=list(e);e[i]+=e[j]
            H+=ring().from_dict({tuple(e):c})*(1+g[j])**(m-e[i])
        W.append(H)
    return getset(W)
def mul(K,i,j):
    # x_j=u/x_i
    W=[]
    for f in K:
        m=deg(f)[j]
        H={}
        for e,c in f:
            e=list(e);e[i]+=m-e[j];H[tuple(e)]=c
        W.append(ring().from_dict(H))
    return getset(W)
def extras(k):
    for c,K,V in variants(k):
        gauge=(0,1,2,3)
        yield (c,),K,V,gauge
        if c=='rescaled':
            I,=k[0];j=1 if I==13 else 3
            yield (c,'mul',j),mul(K,j,4),V,(*gauge,4)
def sums(k):
    for c,K,V,G in extras(k):
        for i,j in combinations(G,2):
            H=combine(K,i,j)
            yield (*c,'sum',i,j),H,V,tuple(v for v in G if v!=j)
def triangle(k,h):
    """After integrating the isolated/pendant leg, split dual-edge parameters by order."""
    x,y,r,s,u,v,t,a,d,c,e,w=g
    X=(x,y)[h]
    if k==((),(1,2,3),(5,)):
        z=s;A,B=d,e
        H=[1+c,(x+r)*(1+c)+y*c,r*(1+c)+y*c]
        V=(0,1,2,3,8,9,10)
    else:
        assert k in [((13,),p,(14,))for p in ((0,2),(1,3))]
        # Exchange 2 and 3 for the second case; labels below are local.
        z=r;A,B=a,c
        H=[1+u,x+y+r+s+y*u,y+r+s+y*u]
        V=(0,1,2,3,4,7,9)
    H.extend([1+B,x+y+X*A,x+y+X*A+z*(1+A)*(1+B),x+y+z,x+y+r+s])
    return ('triangle',h),getset(H),V,(0,1,2,3)

# Auxiliary charts after the ordinary positive Gaussian and single-triple rescaling.
SUPPLEMENT={
    ((),(1,2),(12,)):('gaussian','sum',0,1),
    ((),(3,4),(5,)):('gaussian','sum',0,1),
    ((13,),(1,2),(14,)):('rescaled','mul',1,'sum',0,3),
    ((13,),(1,4),(6,)):('gaussian','sum',0,1),
    ((13,),(2,4),(6,)):('rescaled','sum',1,2),
    ((13,),(3,),(6,)):('gaussian','sum',0,3),
    ((13,),(3,4),(5,)):('rescaled','sum',1,3),
    ((13,),(3,4),(6,)):('rescaled','mul',1,'sum',2,3),
}
TRIANGLES={((),(1,2,3),(5,)),((13,),(0,2),(14,)),((13,),(1,3),(14,))}
def chart(k,c):
    c=tuple(c)
    if c[0]=='triangle':return triangle(k,c[1])
    if 'sum'in c:
        l,K,V,G=chart(k,c[:-3])
        i,j=c[-2:]
        assert i in G and j in G and i!=j
        return c,combine(K,i,j),V,tuple(a for a in G if a!=j)
    return next(q for q in extras(k)if q[0]==c)
def entry(k,C,A=None):
    c,K,V,G=C
    if A is None:
        for kind in (0,1):
            A=options(K,V,kind,G)
            if A is not None:break
    assert A is not None,(k,c)
    (gauge,)=set(V)-set(A)
    assert gauge in G and len(A)==len(V)-1
    W=verify(K,A)
    L={t for v in W for w in v['letters']for t in w}
    assert L<={'-1','1'},(k,L)
    assert all(all(j>0 for e,j in f) for f in K)
    for f in K:
        assert len({sum(e[i] for i in G) for e,j in f})==1
    return dict(chart=c,axes=A,gauge=gauge,signed='1'in L,layers=W)
def lookup(k):
    if k in TRIANGLES:return [entry(k,triangle(k,i))for i in (0,1)]
    if k in SUPPLEMENT:return [entry(k,chart(k,SUPPLEMENT[k]))]
    for kind in (0,1):
        for c,K,V in variants(k):
            A=options(K,V,kind)
            if A is not None:return [entry(k,((c,),K,V,(0,1,2,3)),A)]
    raise ValueError(k)
def save():
    H=[]
    for k in relevant():
        C=lookup(k)
        H.append(dict(key=k,plans=C))
    stats=Counter((str(p['chart'][0]),p['signed'])for h in H for p in h['plans'])
    print(len(H),stats,flush=True)
    (results/'v20rfglobal_paths.json').write_text(json.dumps(H,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':save()

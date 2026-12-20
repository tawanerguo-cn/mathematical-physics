"""The s=0 correction can use the whole T,B quadrant. Integrate two beta variables first."""
from v20rfmemory import *
from v20rfraws import workpath
from flint import fmpq_series as Ser
from itertools import islice
CAP=8
@lru_cache(None)
def reg(c,dc,p):
    """(b(c+u dc))_p stripped of its valuation and derivative at u=0."""
    assert c>0
    v,w=Ser([1],prec=CAP),Ser([],prec=CAP)
    for t in range(min(p,0),max(p,0)):
        y=Ser([t,c]if t else [c],prec=CAP)
        h=Ser([0,dc]if t else [dc],prec=CAP)
        w,v=w*y+v*h,v*y
    if p<0:w,v=-w/(v*v),1/v
    return v,w,int(p>0)
@lru_cache(None)
def beta(c,d,i,j,u,v):
    p=i+1;q=-1-i-j
    a,e,l=reg(c,u,p);b,f,m=reg(d,v,q)
    t,g,n=reg(c+d,u+v,p+q)
    r=l+m-n
    assert r in (0,1)
    V=a*b/t;W=(a*f+b*e-V*g)/t
    return tuple(Poly([0]*r+x.coeffs()[:CAP-r])for x in (V,W))
def collapse(H,F,A,B):
    K=Set(H);r,a=ring().gens()[2:8:5]
    i,j,k,l=(K.lookup[fkey(q)]for q in (r,1+r,a,1+a))
    for u,v in F.items():
        p,d=beta(1,1,u[i],u[j],1,1)
        q,e=beta(1,2,u[k],u[l],-1,1)
        key=list(u);key[i]=key[k]=-1;key[j]=key[l]=0
        t=tuple(key)
        A[t]+=(p*q*v).truncate(CAP)
        B[t]+=((p*e+q*d)*v).truncate(CAP)

def joint(i,c=0):
    ctx.cap=15
    I,g,sec,w=next(chosen(i,c))
    assert g==(12,)
    S,D,E=summed(I,g,None,w,True)
    H,_=surface(S,D,{})
    r=ring().gens()
    assert all((int(H[fkey(f)][0,0]),int(H[fkey(f)][1,0]))==p
        for f,p in zip((r[2],1+r[2],r[7],1+r[7]),[(1,1),(-2,-2),(1,-1),(-3,0)]))
    a=Set(D).lookup[fkey(r[3])]
    A=defaultdict(Poly);B=defaultdict(Poly)
    keys=[k for k in E if k[a]<0]
    print('surface',len(E),len(keys),mem(),flush=True)
    for j in range(0,len(keys),2600):
        v,F=surface(S,D,{k:E.pop(k)for k in keys[j:j+2600]})
        assert v==H
        collapse(H,F,A,B)
        if j%26000==0:print('beta',j,len(keys),len(F),len(A),mem(),flush=True)
    del E
    A={k:v for k,v in A.items()if v};B={k:v for k,v in B.items()if v}
    order=(2,7,6,0,8)
    print('terms',len(A),len(B),mem(),flush=True)
    Q0=memory(H,A,order,0)
    assert not Q0,Q0
    a0=memory(H,A,order,1)
    a1=memory(H,B,order,0)
    return dict(joint=True,i=i,c=c,J=[12],face_order=order,face_size=[len(A),len(B)],div=Q0,plain=a0,derivative=a1,correction=total([a0,a1]))

def jointpath(i,c=0):return results/f'v20rfjoint_{i}_{c}.json'
def verify214():
    i=214;c=0
    r=joint(i,c)
    old=json.loads(fname(i,c).read_text(encoding='utf8'))
    eq=total([v.get('correction',{})for v in old['phases'].values() if v['J']==[12]])
    delta=total([r['correction'],{j:'-('+q+')'for j,q in eq.items()}])
    print('214 delta',delta,flush=True)
    assert not delta
    r['two_sectors']=eq
    write(jointpath(i,c),r)
if __name__=='__main__':
    from v20rfseven_guard import install
    install(1100)
    for i in map(int,sys.argv[1:]):
        if i==214:verify214()
        else:write(jointpath(i),joint(i))

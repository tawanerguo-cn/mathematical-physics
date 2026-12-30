"""NLP ordinary boxes, conditional angular moments and a three-layer Euler reduction."""
from v20rvjet_bpoly import *

from v20rmv_scalar import get,measure,Pij,inc
from v20r10_source import write,read
from flint import fmpq_poly as Pol
ALL=('S','FAf','FFF','FFA','FAA')
base=results/'v20r11box'
def source(lp=False):
    tags=defaultdict(lambda:defaultdict(Pol))
    hist=Counter()
    for c,N,r,key,q in get(chains=[BOX]):
        hist[c,r]+=1
        if lp and r:continue
        for det in range(3):
            hits=[(key,q)]if r or lp else measure(det,key,q)
            for (m,k,W,Z,d,nu,eta),v in hits:
                assert not eta
                if not lp:
                    m=inc(m,det,-1)
                    for i in Pij[det]:W=inc(W,i)
                assert sum(m)-k-d==-2 , (c,N,r,m,k,W,Z,d)
                j=det;flip=int(bool(Z[1]))
                if Z[0] or (not any(Z) and j==2):
                    m=m[::-1];W=W[::-1];Z=Z[::-1];nu=nu[::-1];j=2-j
                elif flip:
                    m=m[1],m[0],m[2];W=W[0],W[2],W[1]
                    Z=Z[0],Z[2],Z[1];j=(1,0,2)[j]
                assert not Z[0]+Z[1]
                tags[c,flip,j][d,nu,m+W+(-Z[2],0)]+=v
    print('source',hist,flush=True)
    for (c,flip,j),T in sorted(tags.items()):
        write(raw(c,flip,j,lp),[[d,nu,p,[str(q)for q in v.coeffs()]]for (d,nu,p),v in T.items()if v])
def raw(c,flip,j,lp):return base/f'input_{int(lp)}_{c}_{flip}_{j}.json.gz'
def load(c,flip,j,lp):
    for d,nu,p,v in read(raw(c,flip,j,lp)):yield d,tuple(nu),tuple(p),Series([Q(x)for x in v],prec=NQ)
@lru_cache(None)
def pack(A,nu,flip):
    G,S=afac(A,nu,flip)
    return G,[(P,i,cv(W))for P,i,W in S]
def start(spec,flip):
    Y={}
    for A,nu,(p,q,f,x,y,r,z,h),op in spec:
        G,A0=pack(A,nu,flip)
        assert not h
        X=(1+q+f+r,1+p+x+y+z,f,q,0,0)
        rho=-2-x-y-r-z
        for P,i,W in A0:
            k=(i,x,y,r,rho,0)
            addterm(Y,(add(X,P),k,G),op*W)
    return compress(Y,1)
def storepath(c,flip,j,lp):
    return base/f'ibp_{int(lp)}_{c}_{flip}_{j}.json.gz'
def compute(c,flip,j,lp=False,op=None):
    dest=storepath(c,flip,j,lp)
    if dest.exists():return
    t=time.time()
    E=op or PolyBox(j,flip)
    I=start(load(c,flip,j,lp),flip)
    T=spread(I,j)
    print('start',c,flip,j,len(I),len(T),round(time.time()-t,2),flush=True)
    Y=polyzero(E,T)
    if j==2 or (j==1 and flip):
        bad=[(p,k,g)for p,k,g in Y if k//4==3-j and Y[p,k,g].length()]
        print('resonant',len(bad),flush=True)
        assert not bad,bad[:2]
    H=polyone(E,Y)
    D=grouped(2,E,H,False)
    if op is None:E.clear()
    rows=[(k,list(g),[str(q)for q in v.coeffs()[:NQ]]) for (p,k,g),v in D.items() if v.length()]
    write(dest,rows)
    print('done',c,flip,j,len(rows),round(time.time()-t,2),flush=True)
def run(lp=False):
    expected=[raw(c,f,j,lp)for c in ALL if not(lp and c=='S')for f in range(1 if c=='FAf'else 2)for j in range(3)]
    if not all(p.exists()for p in expected):source(lp)
    assert all(p.exists()for p in expected)
    for flip in (1,0):
        for j in (2,1,0):
            E=PolyBox(j,flip)
            for c in ALL:
                if not raw(c,flip,j,lp).exists():continue
                compute(c,flip,j,lp,E)
            E.clear()
if __name__=='__main__':run('--lp'in sys.argv)




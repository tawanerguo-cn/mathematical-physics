"""Cross-check the loop with unsubtracted Dirichlet integrals and the angular parts with bubbles."""
from v20jreik_run import *
from v20jpent_check import evalr,transformed,angular_reference
from scipy.special import roots_jacobi,gamma as gam,rgamma
import numpy as np
from math import prod

@lru_cache(None)
def jacobi(a,d):
    z,u=roots_jacobi(64,d-1,a-1)
    return (1+z)*.5,u*2**(1-d-a)

def direct_loop(M,A,nu,eta,X,B):
    r,y,x=X
    powers={k:v+1 for k,v in zip((k for k in M if k>=8),eta)}
    U,V=powers.get(11,0),powers.get(15,0)
    L=1+nu[0]-A+B
    n=1+nu[-1]-A+B
    m=nu[1]+1 if len(nu)==3 else 0
    assert min(L,n,L+m-U)>0
    # s=alpha0+alpha1, z=alpha0/s or z=1 for two soft propagators.
    S,W=jacobi(L+m-U,n)
    Z,T=jacobi(L,m)if m else (np.ones(1),np.ones(1))
    h=y+x*Z
    val=(W@((S[:,None]*h[None,:]+r)**(-V)))@(T*h**(-U))
    return val*gam(A-B)

def eik_basis(top,X,B):
    r,y,x=X
    t=x+y
    q=(t,x) if top==15 else (x/t,)
    z,w=jacobi(1,(2 if top==15 else 1)*B+1)
    if top==15:w=w*(1-t*z)**(-B)
    return [1,*[-B*f*sum(w/(1-f*z))for f in q]]

def reduced_loop(M,A,nu,eta,X,B):
    ans=0
    for top,G,row in loop(M,A,nu,eta):
        V=eik_basis(top,X,B)
        beta=gam(1-B)*gam(1+B)**2/gam(1+2*B)
        for (pw,i),v in row.items():
            ans+=beta*prod(y**p for p,y in zip(pw,(*X,*(1-X))))*V[i]*evalr(v,B)
    return ans

def test_loop():
    items={(key[1],A,nu,eta)for key,ns,ex,A,nu,eta,val in source_rows()}
    items.update([((0,1,3,15),2,nu,(0,))for nu in ((1,0,0),(0,0,1))])
    errors=[]
    for item in items:
        for X,B in (([.31,.42,.27],.23),([.58,.19,.23],.47)):
            if item[1]==2:B+=1
            X=np.array(X)
            Y=direct_loop(*item,X,B)
            V=reduced_loop(*item,X,B)
            errors.append(abs(Y-V)/(1+abs(Y)))
            assert errors[-1]<2e-10,(item,X,B,Y,V)
    print("loop",len(errors),float(max(errors)),flush=True)

def bubble(j,ns,X,B):
    r,y,x=X
    h=1+B
    p,q,f=[i+B*a for i,a in zip(ns,proj(j))]
    return (gam(h)*(x*y*r)**h*(x*y)**p*(x*r)**q*(y*r)**f
            *gam(h+q)*gam(h+f)*gam(-h-q-f)*rgamma(-q)*rgamma(-f)*rgamma(2*h+q+f))

def test_angular():
    table={ns for key,ns,ex,A,nu,eta,val in source_rows()}
    errors=[]
    X=np.array([.31,.42,.27])
    B=.127
    for j in (0,1,2):
        V=transformed(j,X,B)
        base=prod(gam(1+B*(1+a))for a in proj(j))/gam(1+B)
        for ns in sorted(table):
            if sum(ns)==-2:ref=bubble(j,ns,X,B)
            elif min(ns)<-1:ref=angular_reference(j,0,ns,X,B)
            else:continue
            row,G=angular(j,0,ns)
            val=base*sum(evalr(z,B)*V[i]*prod(u**p for u,p in zip((*X,*(1-X)),pw))for (pw,i),z in row.items())
            errors.append(abs(val-ref)/(1+abs(ref)))
            assert errors[-1]<3e-9,(j,ns,val,ref)
    print("angular",len(errors),float(max(errors)),flush=True)


def test_source_and_table():
    from v20rvjet_scalar import lower,Poly
    raw=defaultdict(Poly)
    families=[]
    count=Counter()
    for c,E,M,terms in rows():
        if c not in COLORS or M not in FAMILIES:continue
        families.append([c,list(E),list(M)])
        count[c,M]+=1
        for key,d,w in lower(E,M,terms):
            raw[c,M,key]+=Poly([0]*d+[w])
    fresh={k:v for k,v in raw.items()if v}
    archive={(c,M,k):p for c,M,k,p in get(COLORS)if M in FAMILIES}
    assert archive==fresh
    data=json.loads((results/'v20jreik.json').read_text(encoding='utf-8'))
    assert sorted(families)==data['families'] and len(families)==117
    total=defaultdict(list)
    for j in range(3):
        for top in [11,15]:
            table=json.loads((results/subtotal(j,top)).read_text(encoding='utf-8'))
            for c,M,series in table:
                assert top in M
                total[c,tuple(M)].append(decode(series))
    by_n={(c,tuple(M)):decode(row)for c,M,row in data['by_N']}
    assert set(by_n)==set(count)
    for key,series in by_n.items():
        assert series==merge(*total[key])
        assert len(total[key])==3*sum(k>7 for k in key[1])
        assert not any(v.free_symbols for v in series.values())
    for c in COLORS:
        tab=decode(data['A3_RV_b'][c])
        assert tab==merge(*(v for (k,M),v in by_n.items()if k==c))
    faf=decode(json.loads((results/'v20rvjet_FAf_tri.json').read_text(encoding='utf-8')))
    assert merge(faf)==merge(*total['FAf',(0,1,3,11)])
    print('sources',len(archive),'families',len(families),count,flush=True)


def test_cut3_table():
    file=results/'v20jreik_cut3.json'
    if not file.exists():return
    from v20jpent_full import families
    keys=set(families())
    def load(path):
        data=json.loads(path.read_text(encoding='utf8'))
        D={(c,tuple(E)):decode(v)for c,E,v in data}
        assert len(D)==len(data)==48 and set(D)==keys
        return D
    scans=[load(results/f'v20jreik_cut3det{j}.json')for j in range(3)]
    data=load(file)
    for key,values in data.items():
        assert values==merge(*(s0[key]for s0 in scans))
        assert not any(v.free_symbols for v in values.values())
    print('pinch 3',len(keys),flush=True)

if __name__=='__main__':
    test_source_and_table()
    test_loop()
    test_angular()
    test_cut3_table()

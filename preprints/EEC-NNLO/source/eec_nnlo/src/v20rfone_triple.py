"""I=(13,) and (13,13) for all angular powers: tensor reduction and beta/hypergeometric shifts."""
from v20rfone_data import *
from v20rfone_gauss import R,Z,b,rising,shifted,choose,cap
from v20jetone_reduce import reduce_one
from v20kq import shift,times
from v20input import colors,save_lines,Ctx
from flint import fmpq_series as Rat,ctx
from math import comb,factorial
import sys,time

zero=(0,)*6
ctx3=Ctx.get(('U','D','E'))
U,D,E=ctx3.gens()
G=(1-D+E+U*(D+E-1))/2
F=-(D-(1+D-E)**2/4)*(1-U)**2
def at(i,j):
    z=list(zero);z[i]=j
    return tuple(z)
@lru_cache(None)
def transverse(n):
    q=R(1)
    for j in range(n):q*=R(1+2*j)/(1+2*j+2*b)
    return q
@lru_cache(None)
def tensor(f):
    """Average powers of D_13 modulo D_12. Return powers of U,D,E."""
    Y=defaultdict(Z)
    for j in range(f//2+1):
        t=comb(f,2*j)*transverse(j)
        for exp,c in (G**(f-2*j)*F**j).terms():
            Y[tuple(map(int,exp))]+=c*t
    return {k:v for k,v in Y.items() if v}
@lru_cache(None)
def outer_mono(J):
    masks=Counter(J)
    assert not set(J)-{5,6,7,13,14}
    T={k:masks[l]for l,k in ((6,4),(7,2),(14,0))if masks[l]}
    a=at(4,-masks[5])
    if not T:return [(-1,0,a,1)]
    if len(T)==1:
        j,m=next(iter(T.items()))
        return [(j,m,a,1)]
    assert 4 in T and len(T)==2
    i,=set(T)-{4}
    o=[]
    for t,v in [(4,i),(i,4)]:
        m,n=T[t],T[v]
        for j in range(m):
            f=choose(-n,j)*(-1 if t!=4 and (n+j)%2 else 1)
            Q0=list(a);Q0[t]+=n;Q0[v]+=j;Q0[2-i]-=n+j
            o.append((t,m-j,tuple(Q0),f))
    return o
@lru_cache(None)
def outer(A,B,j,m):
    out=[]
    for (u,v,k),w in shifted(A,6,B,2,m).items():
        q=list(zero)
        if j<0:assert not u and not v and not k
        else:q[j]+=u;q[(j+3)%6]+=v
        out.append((j if k else -1,tuple(q),6*w))
    return out
@lru_cache(None)
def L(l):
    z=R(1)
    for j in range(1,l):z*=(j-3*b)/(j-b)
    for j in range(l,1):z*=R(Q(1,3)) if not j else (j-b)/(j-3*b)
    return z
@lru_cache(None)
def basic(d,k):
    """<D^d/(D-2p.V+C)^k> in the three-letter basis, with the h factor restored."""
    h=1+b
    C=(0,1,-1,0,1,-1);mu=(1,1,-1,0,0,-2);P2=(0,2,0,0,0,-2)
    if d>=0:
        # Gaussian tensor moments after translating by p.
        Y=defaultdict(Z)
        for j in range(d+1):
            i=k-1-j
            q=rising(-b,i)if i>=0 else (-1)**(-i)/rising(1+b,-i)
            z=-h*q*comb(d,j)*rising(h+d-j,j)/factorial(k-1)
            Y[1,shift(times(P2,d-j),times(mu,-i))]+=z
        return dict(Y)
    if d==-1 and k==1:return {(2,times(C,-1)):h}
    Y=defaultdict(Z)
    if k==2:
        for t,l in [(d+1,R(1)),(d,-1-2*d-2*b)]:
            for (i,e),q in basic(t,2 if t==d+1 else 1).items():Y[i,shift(e,times(C,-1))]+=q*l
    else:
        assert d==-2 and k==1,(d,k)
        for (i,e),q in basic(-1,1).items():Y[i,shift(e,times(C,-1))]+=q*(1-2*b)
        for (i,e),q in basic(-1,2).items():Y[i,shift(e,shift(mu,times(C,-1)))]-=2*q
    return {k:v for k,v in Y.items()if v}
def interchange(t):return (t[1],t[0],t[2],t[4],t[3],t[5])
@lru_cache(None)
def inner(d,e,k):
    """Integrate D^d E^e F^-k. Track every interchange of the x,y fractions."""
    if k==0:
        if d>=0 or e>=0:return {}
        assert d==e==-1
        return {(0,0,zero):1+b}
    L0=(0,0,1,0,0,1)
    if not e:return {(0,i,shift(h,times(L0,-k))):w for (i,h),w in basic(d,k).items()}
    if e<0 and d>=0:return {(1-z,i,t):w for (z,i,t),w in inner(e,d,k).items()}
    Y=defaultdict(Z)
    if e<0:
        edges=[(d,e,k-1,1,(-1,-1,0)),(d+1,e,k,-1,(0,-1,1)),(d,e+1,k,-1,(-1,0,1))]
    else:edges=[(d,e-1,k-1,1,(0,-1,-1)),(d,e-1,k,-1,(1,0,-1)),(d+1,e-1,k,-1,(1,-1,0))]
    for a,c,q,sgn,H in edges:
        for (z,i,t),w in inner(a,c,q).items():
            extra=H+zero[:3]
            Y[z,i,shift(t,interchange(extra)if z else extra)]+=sgn*w
    return {k:v for k,v in Y.items()if v}

@lru_cache(None)
def moment(u,v,f,m,k):
    Y=defaultdict(Z)
    for (r,d,e),w in tensor(f).items():
        z0=L(k-1-u-v-m-r)*w
        for key,z in inner(v+d,m+e,k).items():Y[key]+=z0*z
    return {k:v for k,v in Y.items()if v}

def compile_rows(inputs,pergroup=True):
    # First collect the b polynomial to avoid repeating a tensor expansion.
    P=defaultdict(Z);count=Counter()
    for i,I,J,T in inputs:
        if I not in ((13,),(13,13)):continue
        for c,l,X,D0,n,d in T:
            count[c,alive(I,D0)]+=1
            if not alive(I,D0):continue
            u,v,e,f,m=D0;x,w,y,r=X
            if e!=-1:
                e,f=f,e;u,v=v,u;y,r=r,y
                assert not set(J)-{5,13,14}
            elif 5 in J:raise ArithmeticError(('mask 5 belongs to v by convention',D0,J))
            assert e==-1 and f>=0
            A=2+sum(t not in (5,13)for t in J)-w-degree(I,J,X)
            B=3+w
            P[(i if pergroup else -1,c),J,A,B,x,y,r,u,v,f,m,len(I)]+=Q(n,d)*b**l
    table=defaultdict(lambda:defaultdict(Z))
    flip={0:1,1:0,2:2,3:4,4:3,5:5,-1:-1}
    for (C,J,A,B,x,y,r,u,v,f,m,k),p in P.items():
        if not p:continue
        powers=(x+2,y+1,r+1,0,0,0)
        for j,m0,O,sign in outer_mono(J):
            T=shift(powers,O)
            for (z,i,t),w in moment(u,v,f,m,k).items():
                arg=flip[j]if z else j
                V=shift(interchange(T)if z else T,t)
                coeff=p*w*sign
                for j0,extra,fac in outer(A,B,arg,m0):
                    table[j0][C,i,shift(V,extra)]+=coeff*fac
    return {j:{k:v for k,v in T.items()if v}for j,T in table.items()},sorted((c,x,n)for (c,x),n in count.items())

def reduce_save(inputs,tag='native',pergroup=True,order=6):
    tic=time.perf_counter()
    tables,counts=compile_rows(inputs,pergroup)
    print('compiled',[(j,len(t))for j,t in tables.items()],round(time.perf_counter()-tic,2),flush=True)
    data=[]
    for arg in sorted(tables):
        t=tables.pop(arg)
        a=reduce_one(arg,t,cap=order)
        del t
        print('reduced',arg,len(a),round(time.perf_counter()-tic,2),flush=True)
        for ((i,c),k,l),v in sorted(a.items()):
            data.append([i,c,arg,k,l,list(map(str,v.coeffs()[:order]))])
        f=work/('v20rfone_'+tag+'_partial_'+str(arg)+'.json')
        f.write_text(json.dumps(dict(counts=counts,cap=order,rows=data),separators=(',',':'))+'\n',encoding='utf-8')
    dest=results/('v20rfone_'+tag+'_rows.json')
    dest.write_text(json.dumps(dict(counts=counts,cap=order,rows=data),separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':
    reduce_save(source(),pergroup='--total' not in sys.argv)



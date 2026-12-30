"""Contract the positive-axis fourfold transport to eight residues and the common outer projector."""
from v20pure281 import build,unpack_matrix,root,data,source281
from v20rb9_one import project
from v20rb9_fast import outer_fast
from v20rv_fuchs import Sys,B,eye,Mat,C,ctx,half
from v20master_rr import Q,colors
from v20rayform import zero
from v20ray import columns,pivot,projector,rows,eye as qeye
from math import comb
from collections import defaultdict
from functools import lru_cache
import json,gzip
from hashlib import sha256

TAGS=((2,0),(3,1),(1,1),(2,1))
archive=root/'results/v20pure281_rows.json.gz'


def fingerprint(T):
    assert len(T)==1 and T[0][0]==281 and len(T[0][2])==2181
    return sha256(json.dumps(T,separators=(',',':')).encode()).hexdigest()


def archive_rows():
    payload={'source':fingerprint(data((281,)))}
    for tag in TAGS:
        for n in ('fixed',14 if tag==(2,0) else 8):
            name=f'row_{tag[0]}{tag[1]}_{n}'
            with gzip.open(build/f'{name}.json.gz','rt',encoding='utf8')as f:
                payload[name]=json.load(f)
    archive.write_bytes(gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0))
    recorded.cache_clear()


@lru_cache(1)
def recorded():
    return json.loads(gzip.decompress(archive.read_bytes()))


def simple_table(simple):
    out=defaultdict(lambda:defaultdict(Q))
    for (m,p,d,wp,i,j),v in simple.items():
        for (k,z,c,al,s),q in v.terms():
            if c==2:
                out[(wp,0,0,i,j),m,p,int(z),0,int(al)-2,int(s),0,int(k),d][281,'FAA',0]+=q
    return out


def unravel(A):
    lo,j,k=A['lo']
    V={int(l):unpack_matrix(d)for l,d in A['rows'].items()}
    assert j<=0 and min(V)==lo
    # Remove the apparent positive-axis pole order by order in b.
    for _ in range(-j):
        a=zero(V[lo].nrows(),V[lo].ncols())
        Y={}
        for i in range(lo,max(V)+1):
            if i in V:a-=V[i]
            if a:Y[i]=a
        assert not a,(lo,j,k,'apparent pole')
        V=Y
        if not V:break
    return {(p,-k-p):q for p,q in V.items()}


def cached(tag,finite=False):
    n='fixed' if finite else str(14 if tag==(2,0) else 8)
    if archive.is_file():return recorded()[f'row_{tag[0]}{tag[1]}_{n}']
    f=build/f'row_{tag[0]}{tag[1]}_{n}.json.gz'
    return json.load(gzip.open(f,'rt',encoding='utf8'))


def load(tags=TAGS,finite=False):
    tab={}
    src=cached(tags[0])
    V=unpack_matrix(src['basis'])
    ix=pivot(V,V.nrows())
    mats=[unpack_matrix(h)for h in src['matrices']]
    H=unpack_matrix(src['C'])
    for tag in tags:
        A=cached(tag,finite)
        U=unpack_matrix(A['basis'])
        L=columns(U,ix)
        assert L*V==U,tag
        assert L*H==unpack_matrix(A['C'])
        assert all(L*M==unpack_matrix(B)*L for M,B in zip(mats,A['matrices']))
        # The same truncation in all four tags is essential: at mixed orders
        # their higher coefficients need not cancel the D=-4 endpoint pole.
        tab[tag]={k:rows(v,range(1 if finite else 9))*L for k,v in unravel(A).items()}
    D,Y,Z=mats
    assert not Y
    V=D,-D-Z,H,tab
    if tags==TAGS:audit(*V)
    return V


def audit(A,D,H,tab):
    assert not (A*A-A)*H
    n=A.nrows()
    I=qeye(n)
    assert not D*(D+2*I)**2*(D+4*I)
    P=projector(D+4*I)[0]
    assert P.rank()==1 and not (D+4*I)*P
    J=[(a,s,i,j,R)for (a,s),T in tab.items()for (i,j),R in T.items()]
    assert min(j for a,s,i,j,R in J)==-5 and min(i for a,s,i,j,R in J)==-4
    Z=zero(J[0][-1].nrows(),n)
    assert not sum((R for a,s,i,j,R in J if j==-5),Z)
    assert not sum((s*R for a,s,i,j,R in J if j==-5),Z)*P
    assert not sum((a*R for a,s,i,j,R in J if j==-5),Z)*P
    assert not sum(((int(j==-4)-i*int(j==-5))*R for a,s,i,j,R in J),Z)*P


def ac(M):
    return Mat([[C(v) for v in row]for row in M.tolist()])


def first(h,C0):
    # Regulated origin value in the MZV basis to weight seven.
    b=h-1
    pi=C.pi()
    z3=C(3).zeta()
    z5=C(5).zeta()
    U=[C(1),pi**2,z3,pi**4,z5,pi**2*z3,pi**6,z3**2,C(7).zeta(),pi**2*z5,pi**4*z3]
    w=(0,2,3,4,5,5,6,6,7,7,7)
    return Mat([[sum(f*t*b**r for f,t,r in zip(row,U,w))] for row in C0.tolist()])


def half_value(A,D,V,b,N):
    # The boundary splits into exponents 0 and b only.
    n=A.nrows()
    I=eye(n)
    Q=A*V
    parts=((V-Q,0),(Q,b))
    W=Mat(n,1)
    for f,s in parts:
        M=s*I-A*b
        T=M-D*b
        v=f*half**s
        Y=v
        for j in range(1,2*N):
            v=((M+j*I).solve((T+(j-1)*I)*v)/2).mid()
            Y+=v
        W+=Y
    return W


def bulk(h,table,N,finite=None):
    a,d,c,tab=table
    A,D=ac(a),ac(d)
    b=h-1
    V=first(h,c)if finite is None else finite
    Y=half_value(A,D,V,b,N)
    F=Sys(A*b,D*b,Y).wt(0,2*h+1)
    offset=min(n for ta in tab.values()for n,j in ta)
    G=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (al,s),ta in tab.items():
        for (n,j),M in ta.items():
            U=Mat([[b**k for k in range(M.nrows())]])*ac(M)
            for i,v in enumerate(U.tolist()[0]):
                if not v:continue
                for k in range(n-offset+1):
                    G[j+k,0,al-2,s,0][(281,'FAA'),i]+=v*comb(n-offset,k)*(-1)**k
    return F,G,offset


def evaluate(h,table,N,angles=('0.5',),shift='1e-20',finite=None,reg='1e-24'):
    big,simple=table
    F,G,p=bulk(h,big,N,finite)
    w=outer_fast(F,G,p,h,N,angles,shift,reg=reg)[281,'FAA']
    J,D=project(h,simple,N)
    y=outer_fast(J,D,0,h,N,angles,shift,reg=reg)[281,'FAA']
    z=(h-1)**4*B(h,h)
    return {(281,colors[c]):{t:(w[t]/z+y[t])*m for t in angles} for c,m in enumerate((2,-3,1))}


def compile281(T):
    if archive.is_file():assert fingerprint(T)==recorded()['source']
    else:assert T==data((281,))
    return load(),simple_table(source281(T)[1])


def transfer281(h,table,N,angles=('0.5',),shift=None):
    """Laurent-circle callback. At b=.043 use evaluate(...,finite=full(...)) instead."""
    from v20rrsum_eval import euler
    big,simple=table
    F,G,p=bulk(h,big,N)
    delta=C(shift)if shift is not None else C('1e-20')
    reg=2*delta
    w=euler(F,G,p,h,N,angles,delta,reg)[281,'FAA']
    J,D=project(h,simple,N)
    y=euler(J,D,0,h,N,angles,delta,reg)[281,'FAA']
    z=(h-1)**4*B(h,h)
    return {(281,colors[c]):{t:(w[t]/z+y[t])*m for t in angles} for c,m in enumerate((2,-3,1))}


if __name__=='__main__':archive_rows()

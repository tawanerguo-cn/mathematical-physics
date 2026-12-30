"""All FFF/FFA/FAA direct and crossed 03, 013, 07, 0715 A3_RV_b projections."""
from collections import defaultdict
from functools import lru_cache
from math import comb
from time import perf_counter
from pathlib import Path
import json,sys
import sympy as s
from flint import fmpq_poly as Poly
from v20rvjet_scalar import rows,lower
from v20rvjet_aan import alpha_rational,scalar,Extended
from v20rvjet_rat import b,R,put,gamma,reg,norm,combine,N
from v20rvjet_lambda import sign,add,mix,base,shift
from v20rvjet_period import angle,push,moments,period
from v20rvjet_ibp import Euler,addterm
from v20rvjet_aweight import cv
import v20jrplain_angular as ang

res=Path(__file__).resolve().parents[1]/'results'
COLS=('FFF','FFA','FAA')
MASKS=((0,3),(0,1,3),(0,7),(0,7,15))

def inventory(choose=None):
    data=defaultdict(lambda:defaultdict(Poly))
    keys=[]
    for c,E,M,p in rows():
        if c not in COLS or M not in MASKS:continue
        if choose and not choose(c,E,M):continue
        keys.append((c,E,M))
        for key,d,v in lower(E,M,p):
            core,k,X,Z,A,nu,eta=key
            assert sum(core)-k-A==-2 and sum(X)-sum(Z)-sum(eta)-len(eta)==1
            assert len(eta)==int(M[-1]==15)
            data[c,M][key]+=Poly([0]*d+[v])
    assert len(keys)==len(set(keys))
    return keys,{k:{x:y for x,y in rows0.items() if y}for k,rows0 in data.items()}

@lru_cache(None)
def gauss(m):
    """2F1(1-m+b,m-b;1+b;t*u) from G=2F1(b,-b;1+b;t*u)."""
    L=(1,0,1,0,-1);M=(0,0,0,0,-1)
    a=b;p=-b
    Y=base(0);Z=shift(base(1),c=b)
    for d in (1-m,m):
        for _ in range(max(d,0)):
            y=mix(Y,shift(Z,c=1/a))
            z=mix(Z,shift(Y,L,p),shift(Z,L,(a+p)/a),shift(Z,M,-b/a))
            Y,Z=y,z;a+=1
        for _ in range(max(-d,0)):
            y=mix(Y,shift(mix(shift(Z,(0,0,0,0,1)),shift(Y,(1,0,1,0,0),-p)),c=1/(1+b-a)))
            z=shift(mix(Y,shift(y,c=-1)),c=a-1)
            Y,Z=y,z;a-=1
        a,p=p,a
    return Y

def gauss_system():
    A,B=angle((1,-1))
    I=s.eye(2)
    U=(I+A,6*I,-8*I+B)
    D,H=4*I+A,5*I
    T=push(U,(s.diag(D,D),s.diag(H,H)))
    init=[s.Matrix([1,0])]+[s.zeros(2,1)]*N
    return U,T,init

def complement(out,P,X,Z,c,G):
    """Detector coincides with the bubble while a hard complement is attached."""
    p,q,r=P;x,y,z=X
    if Z[0]:
        q,r=r,q;x,y=y,x;Z=(0,Z[0],Z[2])
    assert Z==(0,1,0) and r>=0 and q<=0
    # f^r=(F-p-q)^r. With a single F denominator the only surviving
    # part is (-p-q)^r. Every higher F term leaves one scaleless integral.
    for j in range(r+1):
        m=-q-j;pp=p+r-j
        d=-m
        a=3+x+pp-m
        h=3+y+pp+d
        e=1+z
        V=d-Z[1]
        W=-1-d
        powers=(h-1,a+e+V-1,e-1,a+h+W-1,-a-h-e-V-W)
        r0,J=gamma(((1-m,1),(m,-1)))
        for (dx,k),w in gauss(m).items():
            put(out,(add(powers,dx),k,combine(G,J)),c*r0*sign(r)*comb(r,j)*w)

def noF(out,P,X,Z,c,G):
    """Massless transverse bubble, followed by a simplex Euler integral."""
    p,q,r=P;x,y,z=X
    if Z[0]:
        q,r=r,q;x,y=y,x;Z=(0,Z[0],Z[2])
    assert not Z[0]
    for miss in range(3):
        v=3*int(miss==1);w=3*int(miss==0)
        if (q>=0 and not v) or (r>=0 and not w):continue
        F,H=gamma(((1,1),(1+q,1-v),(1+r,1-w),(-q-r-1,v+w-1)),
                  ((-q,v),(-r,w),(2+q+r,2-v-w)))
        a=2+x+p+q+int(miss!=0)
        d=2+y+p+r+int(miss!=1)
        e=2+z+q+r+int(miss!=2)
        powers=(a+e-1-Z[1],d-1,e-1,a-1,-Z[2])
        put(out,(powers,0,combine(G,H)),c*F)

def attach(T,M,key,C,G,only=None):
    core,k,X,Z,A,nu,eta=key
    pair=int(M[-1]==3)
    P=(core[0]-pair*A,*core[1:])
    if k==0:
        assert pair
        if only in (None,'noF'):noF(T['noF'],P,X,Z,C,G)
        return
    l=next((i for i in range(3)if Z[i]),2)
    ii,jj=[i for i in range(3)if i!=l]
    assert not Z[ii] and not Z[jj]
    for miss in range(3):
        if pair and l!=2 and miss==2:
            assert k==1
            if only in (None,'gauss'):complement(T['gauss'],P,X,Z,C,G)
            continue
        if only and only!='angular':continue
        i,j=ii,jj
        if miss==j:i,j=j,i
        assert miss in (i,l)
        p,q,f=P[2-l],P[2-j],P[2-i]
        x=X[i]+int(i!=miss)
        y=X[j]+int(j!=miss)
        r=X[l]+int(l!=miss)
        e=int(pair and l==2)
        a=int(pair and i==2)-3*int(i==miss)
        d=int(pair and j==2)-3*int(j==miss)
        slopes=(a,d,1+3*int(i!=miss),1+3*int(j!=miss))
        ep=(2+pair-e,5+e,1,1+3*int(l!=miss),-8)
        powers=(1+q+f+r,1+p+x+y-Z[l],0,r,-2-x-y-r+Z[l])
        D=T['angular',slopes,ep]
        for (u,w,m,n,v),t in ang.angular(a,d,f,q).items():
            # Unit factors for t+u-2tu and the extra movable root in IEuler.
            ex=add(powers,(0,0,u,0,0))+(0,w+x,y,m,n)
            put(D,(ex,v,G),C*t)

def prepare(M,terms,only=None):
    pre=defaultdict(R);n,Gn=norm()
    for key,v in terms.items():
        core,k,X,Z,A,nu,eta=key
        g,G=alpha_rational(core,X,Z,A,nu,eta,M)
        reduced=(core,k,X,Z,A,(),())
        put(pre,(reduced,combine(G,Gn)),scalar(v)*n*g)
    T=defaultdict(dict)
    for (key,G),x in pre.items():
        if x:attach(T,M,key,x,G,only)
    return {k:{i:v for i,v in r.items()if v}for k,r in T.items()}

def w_integral(t,slopes):
    E=ang.W(slopes)
    rows0={k:cv(v)for k,v in t.items()if v}
    raw={}
    for (p,k,G),x in ang.compact(rows0,0).items():
        if not x.length():continue
        for (idx,d),w in E.reduce(p[6:],k).items():
            addterm(raw,(add((*p[:6],0),d),idx,G),x*w)
    E.clear()
    r={}
    for (p,k,G),x in ang.compact(raw,1).items():
        if not x.length():continue
        assert not p[-1]
        # b^3 from cv, and one factor b to restore the dlog-normalized w basis.
        r[p[:5],k,G]=R(Poly(x.coeffs()),Poly([0,0,0,0,1]))
    return r

def operators(key):
    if key=='gauss':return gauss_system()
    return ang.system(*key[1:])

@lru_cache(None)
def period0(key):
    if key=='noF':return period('plain',None,(5,3,2,3,0))
    U,T,ini=operators(key)
    return moments(*T,moments(U[0],U[1],ini))

def integrate(key,D):
    if key=='noF':
        E=Euler('plain',None,(5,3,2,3,0))
    else:
        if key!='gauss':
            D=w_integral(D,key[1])
        U,T,ini=operators(key)
        E=Extended(U,T)
    low=min((v.val()for v in D.values()),default=0)
    reduced=E.process(D)
    E.one.cache_clear();E.reduce.cache_clear();E.coeff.cache_clear()
    if not reduced:return {},low
    K=period0(key)
    out=defaultdict(lambda:s.S.Zero)
    for (a,g),v in reduced.items():
        w=v.series(3)
        if not w:continue
        assert min(w)>=3-N
        for m in range(4-min(w)):
            t=sum(reg(g)[i]*K[m-i][a]for i in range(m+1))
            for j,c in w.items():
                if m+j<=3:out[m+j-2]+=c*t
    return {k:s.expand(v)for k,v in out.items()},low

def solve(M,terms,only=None,verbose=False):
    T=prepare(M,terms,only)
    out=defaultdict(lambda:s.S.Zero)
    for k,v in T.items():
        if not v:continue
        if verbose:print(k,len(v),flush=True)
        a,low=integrate(k,v)
        if verbose:print('low',low,'sum',s.N(a.get(1,0),10),flush=True)
        for j,val in a.items():out[j]+=val
    return {j:s.expand(out[j])for j in range(-6,2)}

def run():
    t=perf_counter()
    allrows,terms=inventory()
    assert len(allrows)==186
    total={c:defaultdict(lambda:s.S.Zero)for c in COLS}
    report={}
    for M in MASKS:
        for c in COLS:
            if (c,M)not in terms:continue
            ans=solve(M,terms[c,M],verbose='--trace'in sys.argv)
            for j,v in ans.items():total[c][j]+=v
            n=sum(1 for h,E,m in allrows if h==c and m==M)
            print(c,M,n,len(terms[c,M]),s.N(ans[1],20),round(perf_counter()-t,2),flush=True)
            report[c,''.join(map(str,M))]=dict(count=n,scalars=len(terms[c,M]),A={k:str(v)for k,v in ans.items()})
    data=dict(scope='Bare A3_RV in a=alpha_s/(2 pi), b=-epsilon. Includes all three detector pairs.',
              families=allrows,
              A3_RV_b={c:{j:str(s.expand(y))for j,y in vals.items()}for c,vals in total.items()},
              parts={c+'_'+m:q for (c,m),q in report.items()})
    (res/'v20jrplain.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

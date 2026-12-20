"""Positive-integer RR four-particle angular powers, adjacent squared triples.
b=-epsilon, K convention.  Degree shifts are fixed on the simplex sum(x)=1.
Only this file's v20rfsquare paths are written by the calculation.
"""
import json,gzip,hashlib
from collections import defaultdict,Counter
from functools import lru_cache
from math import factorial,prod
from time import perf_counter
from flint import fmpq as Q,fmpq_poly as Poly,fmpq_series as Jet,ctx
from v20input import results
from v20rfour import base_rows,group_rows,degree,path,generate
from v20jetsquare import (unit,scale,mul,plus,minus,var,v,u,t,y0,y1,y2,Z0,Z1,cov,pair)
from v20jetsquare_reduce import Reduction

ISET={(7,7,15),(7,7,15,15),(13,13,15),(13,13,15,15)}
def groups(N):
    if N==0:
        from v20jetsquare import groups as original
        for i,I,J,T in original():yield i,tuple(I),tuple(J),T
    elif path(N).exists():
        for i,(I,J,T) in enumerate(group_rows(N)):
            if I in ISET:yield i,I,J,T
    else:
        for i,(I,J,T)in enumerate(generate(N,groups=ISET)):
            yield i,I,J,T

def geometry(I,J,X,D):
    kind=I[0];n=len(I)-2
    assert I in ISET and all(i==kind for i in J)
    e,w,z,v,a=D
    f=n-1-sum(D)
    m=(1+X[0]-f-e-w,1+X[1]-f-z-v,X[2]-e-z-a,X[3]-w-v-a)
    if kind==7:
        A=(z,e,f);k=(w,v,a);M=m[:3];p=m[3]
    else:
        A=(a,w,e);k=(f,z,v);M=(m[0],m[2],m[3]);p=m[1]
    alpha=sum(A)+sum(M)-len(J);beta=1+sum(k)+p
    assert min(M+(k if kind==7 else k[1:])+(alpha,beta))>=0
    assert sum(m)==3+len(J)-degree(I,J,X)
    return (kind,n,alpha,beta,sum(A)),A,M,k

def primitives(kind):
    den=minus(unit,t)
    if kind==7:
        W=[v,u,minus(unit,plus(v,u))]
        Z=[Z0,Z1,minus(unit,y2)]
        H=[plus(mul(minus(t,den),x),mul(den,z))for x,z in zip(W,Z)]
        def transverse(i,j):
            g=minus(mul(Z[i],Z[j]),scale(pair(i,j),2))
            a,b=(minus(Z[k],scale(W[k],2))for k in (i,j))
            return mul(t,den,cov,minus(g,mul(a,b)))
        return H,transverse
    assert kind==13
    c=mul(y2,var(6,-1));d=minus(minus(unit,y1),scale(c,2))
    def pairlegs(w):
        A=mul(w,Z0);B=plus(c,mul(d,w))
        return [B,minus(unit,plus(A,B))]
    gain=mul(cov,y0,y1,y2,var(6,-2))
    nn=scale(mul(v,minus(unit,v)),4)
    ww=scale(mul(u,minus(unit,u)),4)
    nw=scale(minus(plus(v,u),plus(scale(mul(v,u),2),den)),2)
    def transverse(i,j):
        return scale(mul(gain,(nn,nw,ww)[i//2+j//2]),1 if i%2==j%2 else -1)
    return pairlegs(v)+pairlegs(u),transverse

@lru_cache(None)
def moments(kind):
    H,cross=primitives(kind)
    pairs={(i,j):cross(i,j)for i in range(len(H))for j in range(i,len(H))}
    @lru_cache(None)
    def wick(labels):
        if not labels:return unit
        a,*W=labels
        p=mul(H[a],wick(tuple(W)))
        for j,count in Counter(W).items():
            Q=W.copy();Q.remove(j)
            p=plus(p,scale(mul(pairs[a,j],wick(tuple(Q))),count))
        return p
    return wick

@lru_cache(None)
def tensor(kind,M,k):
    if kind==7:
        base=mul(var(0,M[0]),var(1,M[1]),*(minus(unit,plus(v,u))for _ in range(M[2])))
        ex=k
    else:
        base=mul(var(0,M[0]),var(1,k[0]),var(6,M[0]+k[0]))
        ex=M[1:]+k[1:]
    terms=tuple(i for i,n in enumerate(ex)for _ in range(n))
    return mul(base,moments(kind)(terms))

def edge(D):return tuple(i for i,n in enumerate(D)for _ in range(-n))
def grouped(T):
    out=defaultdict(list)
    for row in T:out[row[0],edge(row[3])].append(row)
    return out

class Reduce(Reduction):
    @lru_cache(None)
    def signed_gauss(self,p,q):
        """b times the normalized Gauss shift. Records (t power, 1-t power, component, coeff)."""
        if q>=0:return [(j,0,k,g*self.b)for j,k,g in self.gauss(13,p,q)]
        b=self.b
        h=1+b;a=-3*b;d=3*b
        F={(0,0,0):self.one};Z={(0,0,1):self.one}
        norm=self.one
        # Z=theta F/b throughout these p contiguous downward shifts.
        for _ in range(p):
            R=defaultdict(self.zero)
            for (i,l,k),x in F.items():R[i+1,l,k]-=3*x
            for (i,l,k),x in Z.items():
                R[i,l,k]+=x;R[i+1,l,k]-=x
            norm*=(h-a)/(2*h-a-d)
            for key in list(R):R[key]=R[key]/(h-a)
            Z={key:(1-a)*x for key,x in R.items()}
            for key,x in R.items():F[key]=F.get(key,self.zero())+b*x
            a-=1
        for j in range(-q):
            # F+=theta F/d, theta F'=[(d-b+a t)*theta F/d + a t*F]/(1-t).
            # The first beta ratio is singular. Store b times that ratio.
            if not j:norm*=-(2*h-a-d-1)/2
            else:norm*=(2*h-a-d-1)/(h-d-1)
            R=defaultdict(self.zero)
            for (i,l,k),x in F.items():R[i+1,l-1,k]+=a*x
            for (i,l,k),x in Z.items():
                y=x/3 if not j else x/d
                R[i,l-1,k]+=(d-b)*y
                R[i+1,l-1,k]+=a*y
                F[i,l,k]=F.get((i,l,k),self.zero())+y
            Z=R
            d+=1
        return [(i,l,k,norm*x)for (i,l,k),x in F.items()if self.nonzero(x)]

    @lru_cache(None)
    def covariance(self,c):
        return self.one/prod(2*(h+self.b)for h in range(1,c+1))
    def row(self,P):
        return P(self.point)if self.point is not None else Jet(P.coeffs(),prec=self.cap)
    def raw(self,I,J,T):
        # Collapse b-polynomials before multiplying the angular tensor.
        W=defaultdict(Poly);R=defaultdict(Poly)
        for c,j,X,D,p,q in T:W[tuple(X),tuple(D)]+=Poly([0]*j+[Q(p,q)])
        for (X,D),pol in W.items():
            tag,y,M,k=geometry(I,J,X,D)
            for (P,U,t,a,b,g,w,r,l),weight in tensor(I[0],M,k).items():
                R[tag,P,U,t,a+y[0],b+y[1],g+y[2],w,r,l]+=pol*weight
        out=defaultdict(self.zero)
        for t,P in R.items():
            if P:out[t[:-1]]+=self.row(P)*self.covariance(t[-1])
        return {k:v for k,v in out.items()if self.nonzero(v)}

    def integrate(self,I,J,T):
        return self.finish(I[0],self.raw(I,J,T))
    def finish(self,kind,raw):
        stage=defaultdict(self.zero);out=defaultdict(self.zero)
        if kind==13:
            for (tag,p,q,t,r,x,y,w,u),V in raw.items():
                assert not u
                stage[tag,p,q,t]+=V*self.dirichlet(x,y,r,w)
            for (tag,p,q,t),V in stage.items():
                if not self.nonzero(V):continue
                for power,l,k,g in self.signed_gauss(p,q):
                    tg=tag[:-1]+(tag[-1]+l,)
                    for j,a in enumerate(self.outer(*tg,t+power,k)):
                        out[j,-1,-1]+=V*g*a
        else:
            for (tag,p,q,t,r,x,y,w,u),V in raw.items():
                outside=self.outer(*tag,t,0)
                for power,k,g in self.gauss(7,p,q):
                    m=(x+power,y,r+power,u+q-power,0,w+p-power)
                    for j,l in enumerate(outside):
                        stage[j,k,m]+=V*g*l
            out={k:v*self.b for k,v in self.simplex(stage).items()}
        return {k:v for k,v in out.items()if self.nonzero(v)}

def cname(N,i):
    return results/f'v20rfsquare_N{N}_g{i}.json'

def run(N=1,cap=6,only=None):
    R=Reduce(cap);tic=perf_counter()
    for i,I,J,T in groups(N):
        if only is not None and i not in only:continue
        tag=hashlib.sha256(json.dumps(T,separators=(',',':')).encode()).hexdigest()
        f=cname(N,i)
        data=dict(N=N,I=I,J=J,i=i,count=len(T),cap=cap,input_sha256=tag,rows={})
        if f.exists():
            obj=json.loads(f.read_text(encoding='utf8'))
            if obj['input_sha256']==tag and obj['cap']==cap:data=obj
        for (c,E),U in sorted(grouped(T).items()):
            key=str(c)+'_'+'_'.join(map(str,E))
            if key in data['rows']:continue
            P=R.integrate(I,J,U)
            data['rows'][key]=dict(c=c,edge=E,count=len(U),
                periods=[[j,h,l,list(map(str,v.coeffs()))]for (j,h,l),v in sorted(P.items())])
            temp=f.with_suffix('.new')
            temp.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
            temp.replace(f)
        assert sum(x['count']for x in data['rows'].values())==len(T)
        print('checkpoint',i,I,J,len(T),len(data['rows']),round(perf_counter()-tic,2),flush=True)

if __name__=='__main__':run()


"""Independent projective-sector cubature. Expand the unintegrated angular
columns from each energy ordering; no reduction in the three energy variables."""
import numpy as np
from scipy.special import gamma
from v20jetmix import angular,read,results,colors,defaultdict
from v20jetmix_reduce import first
from v20jetind_check import weights,hyper
from time import perf_counter
from itertools import permutations
from functools import lru_cache
import json

@lru_cache(None)
def local(order):
    i,j,k=order
    x,y,r,w,p,q=[np.asarray(z.tolist(),float)for z in first()]
    H={1:x,4:y,2:r,7:w,3:p,6:q,5:-x-y-r-w-p-q}
    a,c,d=1<<i,1<<j,1<<k
    # Ratios A=xj/xi, B=xk/xj. The alphabet is
    # A,B,1+A,1+B,1+A*B,1+A+A*B.
    return H[c]+H[d]+H[c|d],H[d],H[a|c],H[c|d],H[a|d],H[7]

def branches(order,A,B,b,N=64):
    M,L,D,E,P,Q=local(order)
    I=np.eye(4)
    Z=3*gamma(1+b)**2/(gamma(1-b)*gamma(1+3*b))
    H=2*gamma(1+b)*gamma(1-b)/(gamma(1+2*b)*gamma(1-2*b))
    rho,F,G={1:(2,[Z,0,0,Z],[0,-1,1,0]),
             0:(1,[Z,Z/3,Z,-Z/3],[0,-H,-H,2*H]),
             2:(-2,[Z,0,0,Z/3],[0,-1,1,2])}[order[2]]
    u=A/(1+A);v=B/(1+B)
    vals=[]
    for z,Y in [(0,F),(rho,G)]:
        # B first at A=0, in v=B/(1+B), with B^(rho b) removed.
        h=np.array(Y,dtype=complex)
        pol=[h]
        for n in range(1,N):
            q=np.linalg.solve((n+b*z)*I-b*L,b*((L+E)@h))
            pol.append(q);h=h+q
        x=np.polynomial.polynomial.polyval(v,np.array(pol))*(1+B)**(-z*b)
        # A next at fixed B. All terms in this recursion include u^n.
        val=x.copy()
        acc=x.copy();g=x.copy();h=x.copy()
        l=1-B
        U=M+D+P+Q
        for n in range(1,N):
            rhs=(U@acc)-(P@g)*l+(Q@h)*B
            x=(np.linalg.inv(n*I-b*M)@rhs)*(b*u)
            acc=x+u*acc;g=x+(u*l)*g;h=x-(u*B)*h
            val+=x
        vals.append((z,val))
    return vals

def prepare(T):
    rows=[];seen={};groups=set()
    for (o,idx,i,M),v in T.items():
        P=M[:-1]
        mon=tuple(sorted((x,r)for x,r in zip([1,4,2,7,3,6,8,13,9 if o else 12,5],P+(1-sum(P),)) if r))
        if mon not in seen:seen[mon]=len(seen)
        key=i//2*3+(0 if i%2==0 else 2 if o else 1)
        groups.add(idx)
        rows.append((seen[mon],key,idx,[float(w)for w in v.coeffs()]))
    return list(seen),rows,sorted(groups)

def rule(p,V,w):
    if abs(p)>1.e-9:return weights(p,V,w)
    # Finite part at an apparent zero exponent. The corresponding raw residue
    # cancels for each J and color.
    i=np.arange(len(w));H=np.cumsum(np.r_[0.,1./i[1:]])
    return w*((-2*(-1.)**i*(2*i+1)*H)@V)

def sector(perm,n,data,bs):
    allm,rows,idx=data
    a,w=np.polynomial.legendre.leggauss(n)
    V=np.polynomial.legendre.legvander(a,n-1).T
    a=(a+1)/2;w=w/2
    xyz=tuple(x.ravel()for x in np.meshgrid(a,a,a,indexing='ij'))
    base=np.ones_like(xyz[0]);X=[base]
    for x in xyz:X.append(X[-1]*x)
    X=np.array([X[perm.index(i)]for i in range(4)])
    raw={mask:sum(X[i]for i in range(4) if mask>>i&1)for mask in range(1,16)}
    lead={mask:min(perm.index(i)for i in range(4)if mask>>i&1)for mask in raw}
    powers=np.array([[3-i+sum(r for m,r in u if lead[m]>i)for i in range(3)]for u in allm])
    low=powers.min(axis=0)
    z=raw[15]
    common=1/z**5
    for j,x in enumerate(xyz):common*=x**(3-j-low[j])
    table=np.empty((len(allm),len(z)));cache={}
    for k,u in enumerate(allm):
        v=common
        for m,r in u:
            if (m,r)not in cache:cache[m,r]=raw[m]**r
            v=v*cache[m,r]
        table[k]=v
    orient={}
    for g in (12,9):
        i=g^8;other=5^i
        flag=lead[i]>max(lead[other],lead[8])
        x=raw[i]*raw[13] if flag else raw[other]*raw[8]
        y=x/(raw[5]*raw[g])
        assert np.max(y)<.750001
        orient[g]=(flag,y)
    order=tuple(i for i in perm if i!=3)
    I,J,K=order
    A=X[J]/X[I];B=X[K]/X[J]
    def slopes(k,rho):
        T={1:2,2:2,4:2}
        if k:T[k]=2
        else:
            T.update({1:3,4:3,8:1,13:1,5:-2})
        T[1<<K]+=rho;T[1<<J]-=rho
        E=np.array([sum(p for m,p in T.items()if lead[m]>i)for i in range(3)])
        C=sum(p*np.log(raw[m])for m,p in T.items())-8*np.log(z)
        for j in range(3):C=C-E[j]*np.log(xyz[j])
        return E,C
    slopes0={}
    ans=[]
    for b in bs:
        wgt={}
        def measure(k,rho):
            if (k,rho) not in wgt:
                if (k,rho) not in slopes0:slopes0[k,rho]=slopes(k,rho)
                slope,ex=slopes0[k,rho]
                W=[rule(u,V,w)for u in low+b*slope]
                wgt[k,rho]=(W[0][:,None,None]*W[1][None,:,None]*W[2][None,None,:]).ravel()*np.exp(b*ex)
            return wgt[k,rho]
        terms=[[(0,1)]]
        for g,(flag,y)in orient.items():
            h=hyper(b,y)
            terms.append([(0,h)]if not flag else [(g,b*gamma(b)**2/gamma(2*b)),(0,-h)])
        phi=np.zeros((4,3,len(z)),complex)
        for rho,F in branches(order,A,B,b):
            for l,cases in enumerate(terms):
                for m,x in cases:phi[:,l,:]+=F*(measure(m,rho)*x)
        phi=phi.reshape(12,-1)
        pp=table@phi.real.T+1j*(table@phi.imag.T)
        y=defaultdict(complex)
        for i,j,k,v in rows:y[k]+=pp[i,j]*sum(t*b**l for l,t in enumerate(v))
        pref=4*np.exp(-3*np.euler_gamma*b)*gamma(1-b)*gamma(1+2*b)*gamma(1-2*b)/((1-b**2)*b**2*gamma(1+b)**2)
        ans.append([y[k]*pref for k in idx])
    return np.array(ans)

def check(n,m=24,r=.03):
    data=prepare(angular(read()))
    bs=r*np.exp(2j*np.pi*np.arange(m//2+1)/m)
    v=sum(sector(p,n,data,bs)for p in permutations(range(4)))
    v[1:-1]*=2
    a=np.array([((bs[:,None]**(5-k))*v).sum(0).real/m for k in range(7)]).T
    ref=json.loads((results/'v20jetmix.json').read_text(encoding='utf8'))
    refs={(tuple(J),name):np.array(list(map(float,L)))for J,name,p,L in ref['terms']}
    out=[]
    for (J,c),U in zip(data[2],a):
        Y=refs[J,colors[c]]
        err=abs(U-Y)/(1+abs(Y))
        out.append(dict(J=J,c=colors[c],scaled=err.tolist(),values=U.tolist()))
    return dict(n=n,m=m,r=r,rows=out,maximum=max(max(x['scaled'])for x in out))
def run():
    t=perf_counter();outs=[]
    for n in (11,17,23):
        out=check(n,m=24,r=.032)
        print(n,out['maximum'],perf_counter()-t,flush=True)
        outs.append(out)
        (results/'v20jetmix_check.json').write_text(json.dumps(outs,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

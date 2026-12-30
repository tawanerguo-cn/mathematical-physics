"""Transverse cone formula for any five-body pair. The denominator is Feynman combined."""
from itertools import combinations,permutations
from functools import cache
from math import factorial
from v8trace import edges,root,json,log,rrblocks
from scipy.special import roots_jacobi
from collections import Counter
import numpy as np
def rays(x,y,z,r):
    R=z*x*y;A=x-R;B=y-R;m=1-x-y+R;Z=m*R/(A*B)
    assert 0<Z<1 and min(r)>0 and abs(sum(r)-1)<1e-13
    a=np.sqrt(r)
    b=np.array([a[1],-a[0],0]);b/=np.linalg.norm(b)
    V=np.array([b,np.cross(a,b)]).T
    e=np.array([0.,0.,1.])
    W=np.column_stack([V,np.zeros(3)])
    w=[e*np.sqrt(R),*(e*np.sqrt(A*t)for t in r),*(np.sqrt(B)*(np.sqrt(Z)*p+np.sqrt(1-Z)*q*e) for p,q in zip(W,a)),
       *(np.sqrt(m)*(a[i]*W[j]-a[j]*W[i])for i,j in combinations(range(3),2))]
    return np.array(w)
def pencil(W,F,weights):
    masks=[[i for i,(a,b) in enumerate(edges)if e>>a&1 and e>>b&1]for e in F]
    return sum(w*W[m].T@W[m] for m,w in zip(masks,weights))
J=np.diag([1.,1.,-1.])
def spectral(A):
    roots=np.linalg.eigvals(-J@A)
    assert max(abs(np.imag(roots)))<1e-11
    b,c,r=np.sort(roots.real)
    assert r-c>1e-8
    return r,np.array([r-b,r-c]),r+np.linalg.eigvalsh(A[:2,:2])
def fd(A,h,N):
    r,d,u=spectral(A)
    a=3-2*h;b=3-3*h
    assert 1<h<1.5
    w=min(*d,*u)
    t,p=roots_jacobi(N,1,-a)
    t=(1+t)/2
    return w**(1-a)*(p@((np.prod(d[:,None]*(1-t)+w*t,axis=0)**(-a))*(np.prod(u[:,None]*(1-t)+w*t,axis=0)**b)))/sum(p)
def fd_direct(A,h,N):
    def beta(j):
        x,w=roots_jacobi(N,j,j)
        return x,w/sum(w)
    (t,wt),(p,wp),(c,wc)=map(beta,[h-1,h-1.5,h-2])
    t=(1+t)/2
    v=p[:,None,None];u=p[None,:,None]
    s=v*u+np.sqrt((1-u*u)*(1-v*v))*c
    return sum(w*np.sum(wp[:,None,None]*wp[None,:,None]*wc/(A[2,2]+A[0,0]*r+A[1,1]*(1-r)+2*A[0,1]*s*np.sqrt(r*(1-r))+2*A[0,2]*v*np.sqrt(r)+2*A[1,2]*u*np.sqrt(1-r))**2) for r,w in zip(t,wt))
def get(A,W,P,N):
    # -residue at right root; no explicit eigenvector derivatives.
    r,d,_=spectral(A)
    v=.44*min(d)*np.exp(2j*np.pi*np.arange(N)/N)
    t=A+J*(r+v[:,None,None]);p=np.linalg.det(t)
    B=W@np.linalg.inv(t)@W.T
    @cache
    def per(i,j):
        if not i:return 1.
        return sum(B[:,i[0],b]*per(i[1:],j[:k]+j[k+1:])for k,b in enumerate(j))
    out=0
    for m,w in P.terms():
        ii=tuple(k for k,q in enumerate(m)for _ in range(int(q)))
        out+=float(w)*per(ii,ii)
    return (-v*out/p).mean().real/factorial(int(P.total_degree())+1)
def direct(A,W,P,N):
    t,w=np.polynomial.legendre.leggauss(N); t=(1+t)/2
    x=np.exp(2j*np.pi*np.arange(2*N)/(2*N));y=np.ones((2*N,2*N))
    v=np.stack((np.sqrt(t)[:,None,None]*x[None,:,None]*y,np.sqrt(1-t)[:,None,None]*x*y,t[:,None,None]*0+y),axis=-1)
    vals=abs(v@W.T)**2
    f=np.einsum('...i,ij,...j->...',v.conj(),A,v).real
    r=0
    for mm,a in P.terms():
        s=float(a)
        for i,p in enumerate(mm):
            if p:s=s*vals[...,i]**int(p)
        r+=s
    return w@np.mean(r/f**(2+int(P.total_degree())),axis=(1,2))/2
def map_pair(pair):
    a=pair+tuple(i for i in range(5) if i not in pair)
    return [edges.index(tuple(sorted((a.index(i),a.index(j)))))for i,j in edges]
def witness(F,order):
    edge={edges[order[k]] for k,(i,j) in enumerate(edges) for m in F if m>>i&1 and m>>j&1}
    e=any(i==0 for i,j in edge)
    q={j for i,j in edge if i==1}
    u={9-i-j for i,j in edge if i>1}
    if e and len(u)+len(q)>=2:return "constant_plus_two"
    if len(q)==3:return "all_q"
    if len(u)>=2 and q:return "two_u_and_q"
    if len(q)==2 and (u&q):return "two_q_incident_u"
    raise ValueError((edge,F,order))
def run():
    pars=.38,.29,.725,[.18,.34,.48]
    W0=rays(*pars)
    assert np.allclose(W0.T@W0,np.diag([W0.T.dot(W0)[0,0]]*2+[1-W0.T.dot(W0)[0,0]]))
    h=1.27
    A=pencil(W0,[6,7,12,28,24,17],[.09,.18,.17,.15,.22,.19])
    f=fd(A,h,48);g=fd_direct(A,h,36)
    log(f,g);assert abs(f/g-1)<1e-10
    out={}
    for src in ['RRq','RRi','RRs','RRg']:
        rows=list(rrblocks(src));E={tuple(sorted(e))for c,w,e,p in rows}
        nrow=Counter();proof=Counter()
        for pair in edges:
            W=W0[map_pair(pair)]
            for F in E:
                proof[witness(F,map_pair(pair))]+=1
                M=pencil(W,F,[1/len(F)]*len(F))
                nrow[np.linalg.matrix_rank(M,tol=1e-11)]+=1
                spectral(M)
        log(src,len(E),nrow)
        cases=[]
        for j,col in enumerate(sorted({c for c,w,e,p in rows})):
            pair=edges[(2+3*j)%10]
            W=W0[map_pair(pair)]
            for c,w,F,P in rows:
                if c!=col or not w(0) or not P or len(F)!=6:continue
                aa=np.arange(2,8)/27
                A=pencil(W,F,aa)
                if np.linalg.cond(A)>7 or np.max(abs(A[:2,2]))<.01:continue
                x=direct(A,W,P,20);y=get(A,W,P,64)
                if abs(y)<.003:continue
                log(col,pair,F,x,y,x/y-1)
                if abs(x/y-1)>2e-8:x=direct(A,W,P,32)
                assert abs(x/y-1)<2e-8
                cases.append(dict(col=col,pair=pair,F=list(map(int,F)),numerator_terms=len(P),raw_weight=str(w(0)),phase=x,residue=y,relative=abs(x/y-1)))
                break
        assert len(cases)==len({c for c,w,e,p in rows})
        out[src]=dict(ext=len(E),rank_certificate=proof,ranks={str(k):v for k,v in nrow.items()},cases=cases)
    (root/'results/v9cone.json').write_text(json.dumps(dict(params=pars,h=h,fd=f,direct=g,sources=out),indent=2)+'\n')
if __name__=='__main__':run()

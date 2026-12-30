"""Independent covariant Clifford currents for the FFf,FAf kernels, including numerator-only J=1."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from fractions import Fraction
import json,time
import numpy as np
import cdrq5 as c
import abrr_tree as b
from singlet_born import matrices
from phase_mom3 import F

def integer_event():
    # All energies and three-momenta in units 1/30.
    v=np.array([[3,3,0,0],[10,-6,8,0],[8,0,-8,0],[4,0,0,4],[5,3,0,-4]])
    m=np.diag([1,-1,-1,-1])
    h=v@m@v.T
    assert np.all(v.sum(axis=0)==[30,0,0,0]) and not np.any(h.diagonal())
    return v/30,[F(int(h[i,j]),450) for i,j in c.PAIRS]

def event(rng,D):
    # Generic extra-dimensional external kinematics.
    p=rng.normal(size=(5,D))
    p[-1,1:]=-p[:-1,1:].sum(axis=0)
    p[:,0]=np.linalg.norm(p[:,1:],axis=1)
    return p/p[:,0].sum()

def sij(p):
    t=p[:,0]
    X=2*(t[:,None]*t[None,:]-p[:,1:]@p[:,1:].T)
    return [X[i,j] for i,j in c.PAIRS]

@lru_cache(None)
def gamma(D):
    return matrices(D)
def spins(p):
    # Construct positive-energy spinors from the Gram matrix gamma.p gamma^0.
    D=p.shape[1]
    G=gamma(D)
    rank=len(G[0])//2
    eta=np.array([1]+[-1]*(D-1))
    def basis(u):
        X=np.einsum('a,aij->ij',u*eta,G)@G[0]
        y,V=np.linalg.eigh(X)
        B=V[:,rank:]*np.sqrt(y[rank:])
        assert np.linalg.norm(B@B.conj().T-X)<5e-13
        return B
    a,b,c,d=map(basis,p[:4])
    return a.conj().T@G[0],b,c.conj().T@G[0],d

def direct(p,J):
    """All pair products. No Wick kernels or unphysical gauge replacements used."""
    D=p.shape[1]
    G=gamma(D)
    eta=np.array([1]+[-1]*(D-1))
    n=len(G[0])//4
    a,b,c,d,g=p
    K=c+d;L=K+g
    def inv(q):
        t=np.dot(q*eta,q)
        if J is None:return 1/t
        return sum((1-t)**k for k in range(J))
    def contract(M,q):return np.einsum('a,aij->ij',q*eta,M)
    def prop(q):return contract(G,q)*inv(q)
    S,T=inv(K),inv(L)
    A,B,C,E=spins(p)
    U,R,W,V,Y,Z,M,N=[prop(h) for h in (a+g,-b-K,-b-L,-b-g,a+L,a+K,c+g,-d-g)]
    j=C@G@E
    norm=np.zeros((16,16))
    # For a sum of tensor products U_r (x) V_r, Gram terms are
    # (U_r,U_s)*(V_r,V_s). This avoids explicit rank-four external spin arrays.
    idx=np.r_[np.arange(6)*D,6*D+np.array([0,D,2*D,3*D,3*D+1]),9*D+2+np.array([0,D,2*D,3*D,3*D+1])]
    for mu,H in enumerate(G):
        left=A@G@Y@H@B
        right=A@H@W@G@B
        for rho,Fg in enumerate(G):
            us=[];vs=[]
            def join(X,Y):
                us.append(X*eta[:,None,None]);vs.append(Y)
            def outer(X,Y):
                us.append(X[None,:,:]);vs.append(Y[None,:,:])
            join(A@Fg@U@G@Y@H@B,j*S)
            join(A@Fg@U@H@R@G@B,j*S)
            join(A@H@W@Fg@R@G@B,j*S)
            join(A@G@Z@Fg@Y@H@B,j*S)
            join(A@G@Z@H@V@Fg@B,j*S)
            join(A@H@W@G@V@Fg@B,j*S)
            for cur in [left,right]:
                join(cur,C@Fg@M@G@E*T)
                join(cur,C@G@N@Fg@E*T)
                join(cur,j*((-L-K)[rho]*S*T))
                outer(contract(cur,K-g),j[rho]*S*T)
                outer(cur[rho],contract(j,g+L)*S*T)
            # 6D plus (3D+2) twice.
            def gram(x):
                v=np.concatenate(x).reshape(12*D+4,-1)
                return v@v.conj().T
            P=(gram(us)*gram(vs)).real
            norm+=eta[mu]*eta[rho]*np.add.reduceat(np.add.reduceat(P,idx,axis=0),idx,axis=1)/n**2
    return norm

def projections(M):
    P=np.array([1.]*6+[0]*10)
    S=np.array([0.]*6+[1.,1.,0,0,0]*2)
    W=np.array([.5]*3+[-.5]*3+[-.5,.5,1.,1.,1.]*2)
    ff=P@M@P+S@M@S
    ca=W@M@W-ff/4
    return np.array([ff,ca])/32

def evaluate(poly,s):
    return sum(float(t)*np.prod([a**int(p) for a,p in zip(s,k) if p]) for k,t in poly.to_dict().items())

def cliff(p,J):
    D=p.shape[1]
    S=sij(p)
    m=direct(p,J)
    ref=c.numeric(S,D,J,pairs=True)
    e1=max(abs(m[i,j]-v) for (i,j),v in ref.items())/np.max(abs(m))
    y=projections(m)
    f=np.array(c.numeric(S,D,J))
    e2=np.max(abs(y-f))/np.max(abs(y))
    if J==1:
        z=np.array([evaluate(poly,S) for poly in c.poly(D,J)])
        e3=np.max(abs(y-z))/np.max(abs(y))
    else:e3=None
    print('D',D,'J',J,'pair',e1,'color',e2,'poly',e3,'values',y,flush=True)
    assert max(e1,e2,e3 or 0)<5e-11
    return dict(D=D,J=J,cliff=y.tolist(),pairs=float(e1),color=float(e2),poly=float(e3) if e3 is not None else None)

def bare(rng):
    rows=[]
    for k in range(8):
        p=b.event(rng)
        while min(b.inv(p))<.008:p=b.event(rng)
        s=b.inv(p)
        t=np.array(c.numeric(s))
        h=b.sums(p)
        v=np.array([h['CF2f'],h['CFCAf']])/32
        TT1=sum(sum(b.probe(p[list(o)],'python')[:2]) for o in [(0,1,2,3,4),(1,0,2,3,4),(0,1,3,2,4),(1,0,3,2,4)])/4
        TT3=sum(b.probe(p,'python')[2:])
        r=np.array([TT3/4,(TT1-TT3)/8])
        err=[float(np.max(abs(z-t))/np.max(abs(t))) for z in [v,r]]
        print('D4 unregulated',k,err,flush=True)
        assert max(err)<1e-10
        rows.append(dict(invariants=s.tolist(),wick=t.tolist(),tree=v.tolist(),eerad=r.tolist(),scaled=err))
    return rows
def checks():
    start=time.time()
    rng=np.random.default_rng(57682019)
    p,s=integer_event()
    valid=[]
    for D in (4,6,8,10):
        q=np.pad(p,((0,0),(0,D-4)))
        row=cliff(q,1)
        row['kinematics']='rational 4D embedding'
        valid.append(row)
    # Separate D-dimensional event in each of D=4,6,8.
    for D in (4,6,8):
        v=event(rng,D)
        for J in (None,1,2):
            row=cliff(v,J)
            row['kinematics']='generic'
            row['p']=v.tolist()
            valid.append(row)
    exact={}
    for D,J in [(4,1),(4,2),(F(7,2),1),(F(7,2),2),(F(11,3),1)]:
        values=[P(*s) for P in c.poly(D,J)]
        y=c.numeric(s,F(D),J)
        assert tuple(values)==tuple(y)
        print('exact',D,J,*values,flush=True)
        exact[f'D={D} J={J}']=list(map(str,values))
    # Cubic dependence on D checked by comparing with independent Clifford evaluations.
    D=F(7,2)
    u=[float(v) for v in c.numeric(s,D,1)]
    nodes=[4,6,8,10]
    interp=sum(np.array(row['cliff'])*float(c.prod((D-d)/(k-d) for d in nodes if d!=k)) for k,row in zip(nodes,valid[:4]))
    err=max(abs(interp-u))/max(map(abs,u))
    assert err<1e-11
    print('D=7/2 via independent Clifford interpolation',err,flush=True)
    roots=bare(rng)
    data=dict(exact=exact,interpolation_error=float(err),cliff=valid,bare=roots)
    (c.ROOT/'results/cdrq5_check.json').write_text(json.dumps(data,indent=1)+'\n')
    print('seconds',time.time()-start)
if __name__=='__main__':checks()

"""Independent Dirac-chain test for the 52 tree products, including finite regulators."""
import singlet_rr3 as s
from singlet_eik_tree import G,GAMMA,ETA,UNIT,spinors,slash,dot,five,real
from verify_poly3 import invariants,events
from itertools import permutations
from math import prod
import numpy as np
import json
def W(x,n):return 1-(1-x)**n
def current(p,photon,emitter,J):
    u=[spinors(z) for z in p[:4]]
    other=2-photon
    k=p[4];link=p[other]+p[other+1]+(k if emitter==other else 0)
    # 0 photon, 1 exchanged gluon, 2 real
    vertices={photon:[(0,-UNIT),(1,link)],other:[(1,-link)]}
    vertices[emitter].append((2,k))
    def chain(i):
        total=0
        for order in permutations(vertices[i]):
            M=u[i].conj().T@GAMMA[0];q=p[i]
            for j,(axis,v) in enumerate(order):
                M=M@G[axis]
                if j+1<len(order):
                    q=q+v;t=dot(q,q)
                    only_pair=(j==0 and axis==2) or (j+2==len(order) and order[-1][0]==2)
                    M=M@(slash(q)*((1 if only_pair else W(t,J))/t))
            total=total+M@u[i+1]
        return total
    h=dot(link,link)
    return np.einsum('mbrij,mbrkl,b->mrijkl',chain(0),chain(2),ETA)*(1 if emitter==photon else W(h,J))/h
def direct(p,N,L,J):
    t=five({(q,e):current(p,q,e,J) for q in (0,2) for e in (0,2)})
    return t*W(2*p[-1,0],N)/64*prod(W(2*dot(p[i],p[j]),L) for i,j in [(0,1)]*2+[(2,3)]*2+[(k,4) for k in range(4)])
def val(P,x):
    ex=np.array(P.monoms(),dtype=int)
    c=np.array([float(s.rat(q)) for q in P.coeffs()])
    for i in range(ex.shape[1]):c*=x[i]**ex[:,i]
    return float(c.sum())
def run():
    rng=np.random.default_rng(31802)
    p,_=events(rng.uniform(.22,.74,(10,8)),5)
    x=invariants(p)
    result=[]
    ref=np.array([real(v)/64 for v in p])
    test=np.zeros(len(p))
    for keys,m in s.termsS().items():
        test+=np.array([val(m,z)/prod(val(s.mass2(k),z) for k in keys) for z in x.T])
    err=max(abs(test-ref)/(1+abs(ref)))
    print('raw',err,flush=True)
    result.append(dict(test='raw',error=float(err)))
    for N,L,J in [(1,1,1),(1,1,2),(2,1,2)]:
        P=s.five(N,L,J)
        ref=np.array([direct(v,N,L,J) for v in p])
        # evaluate with repeated Horner substitution on the first few events
        values=[]
        for z in x.T:
            Q=P
            for i,t in enumerate(z):
                Q=Q.subs({i:s.F(round(t*2**54),2**54)})
            values.append(float(s.rat(Q.leading_coefficient())))
        err=max(abs(np.array(values)-ref)/(1e-6*max(abs(ref))+abs(ref)))
        print(N,L,J,err,flush=True)
        result.append(dict(test=[N,L,J],error=float(err)))
    (s.ROOT/'results/srr3_check.json').write_text(json.dumps(result,indent=2)+'\n')
    assert max(v['error'] for v in result)<1e-9
if __name__=='__main__':run()

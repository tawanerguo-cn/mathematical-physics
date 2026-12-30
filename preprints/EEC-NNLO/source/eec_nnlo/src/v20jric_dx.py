"""Independent transverse-dimensional reduction of common FAA detector 02, i1."""
from v20jric_d import *
from v20jric_p import last,norm
from v20rvjet_rat import poch
from v20rvjet_push import Push,Mat,P
from v20rvjet_euler import pack,shape
from v20rvjet_fastpush import FastEuler
from v20rvjet_taylor import Taylor
from v20jpent_seed import axis
from v20jpent_finala import final
from v20input import results
from math import comb,factorial,prod
from functools import lru_cache
from collections import defaultdict
import json,sys
Lx=1+(1+a)*X
Ly=1+(1+a)*Y
D0=1+(1+a)*(X+Y)
def rf(x,n):return prod((x+i for i in range(n)),start=R(1))
def down(x,n):return rf(x+1-n,n)/factorial(n)
@lru_cache(None)
def coefficients(p,q,m):
    J=2-p-q-m
    assert J>=0
    terms=[]
    for k in range(J+1):
        n0=2-k-q-m
        u=(-1)**(J-k+m)*comb(J,k)*poch(2,-1)/poch(2-k,-1)*factorial(m)
        for z in range(n0+1):
            v=u*comb(n0,z)*rf(3*b-q,z)*poch(2-k-m-z,-2)
            e=2-k-m-z
            for r in range(min(n0-z,m)+1):
                for t in range(m+1-r):
                    l0=m-r-t
                    cf=v*comb(n0-z,r)*down(2*b-e,t)*down(q-z-3*b,l0)
                    if cf:terms.append(((z,r,J-k,n0-z-r,-e-t,q-z-l0,t),cf))
    return terms

def rows1(tag,src=None):
    if src is None:src=last(1,1)
    out=defaultdict(R)
    form=-norm()[0]*2/(b*(4*b-2))
    for pw,nu,eta,A0,hf,val in src:
        if tag and tag!=hf:continue
        p,q,m,i,j,k,v,w,d0,g=map(int,pw)
        assert (w,d0,g)==(0,0,1) and not eta and tuple(nu)==(1,0,0) and A0==2
        for (ix,iy,l,u,z,lx,ly),q0 in coefficients(p,q,m):
            for m0 in range(2):
                for m1 in range(u+1):
                    for m2 in range(ly+1):
                        for m3 in range(v+1):
                            ex=(ix+i+m1,iy+j-1+u-m1+m2+m3,-2-i-j-k-v,l-m0,z+m0,lx,m2)
                            out[m0,ex]+=val*form*q0*comb(u,m1)*comb(ly,m2)*comb(v,m3)
    T=[]
    for (slot,ex),cf in out.items():
        if cf:
            seq=tuple((z,t)for z,t in zip((X,Y,S,a,D0,Lx,1+a),ex)if t)
            T.append((seq,slot*2+1 if tag else slot,cf))
    return T
def connect(tag):
    I=s.eye(2)
    B=s.Matrix([[0,0],[-1,1]])
    C=s.Matrix([[0,0],[1,-2]])
    F=[(X,4*I),(Y,I),(S,-8*I+B),(1+a,-I+B),(a,-B-C),(D0,2*I+C),(Lx,-3*I)]
    if not tag:return F
    E=[(z,s.kronecker_product(M,I))for z,M in F]
    h0=s.kronecker_product(I,s.Matrix([[0,0],[-4,0]]))
    h1=s.kronecker_product(I,s.Matrix([[0,0],[4,4]]))
    return E+{'v':[(Y,h0),(1+Y,h1)],'z':[(X,h1),(1+X,h0)],'r':[(X+Y,h0),(S,h1)]}[tag]

def ini(tag):
    F=seed()
    if not tag:return F
    if tag in ('v','r'):K=[s.S.Zero,s.S.Zero]+[-(-4)**k*s.zeta(k)for k in range(2,len(F))]
    else:
        K=reg(gamma(((1,4),(1,-4)))[1]).copy();K[0]=0
    return [sum((s.kronecker_product(F[k-j],s.Matrix([int(j==0),K[j]]))for j in range(k+1)),s.zeros(4,1)).applyfunc(s.expand)for k in range(len(F))]
def solve1(tag,src=None,prefix='dx'):
    U=Push(connect(tag),'X')
    V=Push(U.next,'Y',endpoint=0)
    G=[U,V]
    T=pack(rows1(tag,src),3)
    print('start',tag,shape(T),flush=True)
    for e in G:
        op=(FastEuler if e is U else Taylor)(e)
        T=op.run(T)
        print('after',e.name,shape(T),flush=True)
    if not shape(T)[1]:
        from v20jric_lastseven import extend
        extend()
    W=ini(tag)
    W=axis(U,W,order='aYX')
    from v20jpent_seed import start0,endpoint,project
    post,L0,R1,Rsum=start0(V,W,order='aYX')
    print('L R polynomials',V.M[0].minpoly(),Rsum.minpoly(),flush=True)
    addL,unused=endpoint(V.M[0],L0)
    addR,unusedR=endpoint(Rsum,R1)
    assert not any(unusedR)
    from v20jpent_seed import plus
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for x in post:plus(x[k],addR[k],-1)
    W=project(V,post,unused)
    t=final(G,T,W)
    R0=reg(gamma_key())
    ans={k:s.expand(sum(R0[i]*t[k-i]for i in range(min(k+7,len(R0)))))for k in range(-6,2)}
    print('result',tag,[str(v)[:75]for v in ans.values()],flush=True)
    (results/('v20jric_'+prefix+'_'+str(tag)+'.json')).write_text(json.dumps(ans,indent=1,default=str)+'\n',encoding='utf8')
    return ans
if __name__=='__main__':solve1(0 if '0'in sys.argv else sys.argv[1])

"""Independent checks of both pentagon reductions in the NLP bin."""
if __name__=='__main__':
    from v20rfguard import guard
    guard(900)
from v20rnagsp_reduce import (engine,table,table_fast,zero_eik,simple,results,reversed_j,angular,
                              colors,fullterms,grouped,stamp,read,path,R)
from v20rnagsp_sum import matrix,contract,powers
from v20jpent_check import transformed,angular_reference,evalr,proj,dimension
from scipy.special import gamma,rgamma,beta,roots_jacobi,poch
from math import factorial
from collections import defaultdict
from functools import lru_cache
import sympy as s
import numpy as np
import mpmath as mp
import json

def shapes():
    loops={0:set(),3:set()}
    angles=defaultdict(set)
    for i in (0,3):
        for j in range(3):
            for c in colors:
                rows=fullterms(c,i,j)
                assert len(rows)==read(path(i,j,c))['raw']
                for pw,nu,eta,A,z in rows:
                    loops[i].add((A,nu,eta))
                    p,q,f=pw[:3]
                    h,n=((reversed_j(j),(f-A,p,q))if i==0 else (j,(p-A,q,f)))
                    angles[h].add((pw[-1],n))
                fullterms.cache_clear()
    return loops,angles

def rat(v,a):
    if not isinstance(v,R):return mp.mpf(str(v))
    def P(x):return mp.polyval(list(map(lambda k:mp.mpf(str(k)),x.coeffs()))[::-1],a)
    return P(v.u)/P(v.v)

@lru_cache(None)
def jac(a,b,n):
    z,w=roots_jacobi(n,b-1,a-1)
    return (z+1)/2,w/sum(w)
def reference(cut,A,nu,eta,x,r,b,N):
    # Original two-parameter Dirichlet simplex, Gauss-Jacobi after factoring the
    # isolated zero of Lambda in pinch 0. No contiguous relations or Euler IBP.
    l,m,n=1+nu[0]-A+b,1+nu[1],1+nu[2]-A+b
    k=1+eta
    d=l+m-(k if cut==0 else 0)
    assert min(l,m,n,d)>0
    z,w=jac(l,m,N)
    if cut==0:
        avg=w@((1-x)*z+r*(1-z))**(-k)
    else:
        u,v=jac(d,n,N)
        lam=u[:,None]*(z+(1-x)*(1-z))+r*(1-u[:,None])
        avg=v@(lam**(-k))@w
    return gamma(A-b)*beta(d,n)*beta(l,m)*avg

def eik_check(loops):
    mp.mp.dps=55
    x,r,B=map(mp.mpf,('.29','.37','2.37'))
    y=1-x-r;w=r/(1-x);t=1-r
    X=(r,y,x,t,1-y,1-x)
    Y=[mp.mpf(1)]+[-B*q*mp.quad(lambda z:(1-z)**(2*B)*(1-t*z)**(-B)/(1-q*z),[0,1])for q in (t,x)]
    J=(B*w*mp.quad(lambda z:z**(B-1)/(w+(1-w)*z),[0,1]),mp.mpf(1))
    H=mp.gamma(1-B)*mp.gamma(1+B)**2/mp.gamma(1+2*B)
    expected=tuple((-1)**p+2-2**p for p in range(2,7))
    out={}
    for i,cases in loops.items():
        errs=[]
        for A,nu,eta in sorted(cases):
            if i==0:
                a,g,d=zero_eik(nu,eta,A)
                z=rat(a,B)*(1-x)**(-1-eta)*sum(rat(v,B)*w**h*(1-w)**p*J[j]for (h,p,j),v in d.items())
            else:
                g,d=simple(15,A,nu,eta+1)
                z=sum(rat(v,B)*mp.fprod(u**e for u,e in zip(X,p))*Y[j]for (p,j),v in d.items())
            assert g==expected
            q=float(H*z)
            ref=[float(reference(i,A,nu,eta,float(x),float(r),float(B),N))for N in [16,26]]
            errs.append([A,nu,eta,q,ref,abs(q-ref[-1])/abs(ref[-1]),abs(ref[0]-ref[-1])/abs(ref[-1])])
        out[i]=dict(count=len(errs),max_relative=max(t[-2]for t in errs),
                    max_ref_change=max(t[-1]for t in errs),worst=max(errs,key=lambda t:t[-2]),
                    max_eta=max(t[2]for t in errs))
        stamp('lambda',i,out[i])
        assert out[i]['max_relative']<2e-11
    return out

def residue(j,g,ns,X,B):
    h=1+B-g
    a=B*np.array(proj(j))+np.array(ns)
    d=-(2-2*g+sum(ns))
    p=gamma(h)*np.prod(X)**(-g)*np.prod(gamma(h+a)*rgamma(-a)*X**(-h-a))
    v=[1.]
    for t,u in zip(a,X):
        v=np.convolve(v,[poch(h+t,l)*poch(1+t,l)/factorial(l)/u**l for l in range(d+1)])
    return evalr(dimension(g),B)*(-1)**d*factorial(d)*p*v[d]
def angle_check(cases):
    X=np.array([.43,.31,.26]);B=.127;T=np.r_[X,1-X]
    errs=defaultdict(list)
    for j in range(3):
        v=transformed(j,X,B)
        H=np.prod(gamma(1+B*(1+np.array(proj(j)))))/gamma(1+B)
        for g,ns in sorted(cases[j]):
            k=2-2*g+sum(ns)
            q=(angular_reference(j,g,ns,X,B)if k>0 else residue(j,g,ns,X,B))
            c,_=angular(j,g,ns)
            z=H*sum(np.prod(T**w)*evalr(t,B)*v[i]for (w,i),t in c.items())
            err=float(abs(q-z)/(1+abs(q)))
            assert np.isfinite(err)
            errs['integral'if k>0 else'residue'].append([j,g,ns,k,float(q),float(z),err])
        stamp('angles',j,len(cases[j]))
    out={h:dict(count=len(a),max_scaled=max(t[-1]for t in a),worst=max(a,key=lambda r:r[-1]))
            for h,a in errs.items()}
    stamp('angles',out)
    assert all(t['max_scaled']<2e-8 for t in out.values())
    return out


def old_series(E,cut,j=None):
    name='cut0'if cut==0 else f'cut3det{j}'
    f=results/f'v20jpent_{E}_{name}.json'
    t=json.loads(f.read_text(encoding='utf8'))
    return {k:s.sympify(t.get(str(k),'0'))for k in powers}

def lp_check():
    # Replace the NLP input with the old FAf primary and Gram source.
    from v20jpent_allzero import source0
    from v20jreik_cut3 import sources
    log=[]
    for i in (0,3):
        M=[]
        for j in range(3):
            D=engine(i,j)
            docs={}
            for E in (7,14):
                source=source0('FAf',E,j)if i==0 else sources(('FAf',E),j)
                rows,_=table(source,i,j)
                for h in (1,2):
                    rows=grouped(h,D,rows,False)
                docs[E]=[(k,g,v.coeffs())for (p,k,g),v in rows.items()if v.length()]
            D.clear()
            level=max(6-next(h for h,x in enumerate(V)if x)for t in docs.values()for _,_,V in t)
            M.append(contract(matrix(i,j,level),docs))
        for E in (7,14):
            for det in ([None]if i==0 else [0,1,2]):
                ref=old_series(E,i,det)
                for k in powers:
                    v=sum(q[E][k]for q in M)if det is None else M[det][E][k]
                    assert not s.expand(v-ref[k]),(i,E,det,k,v,ref[k])
                log.append([i,E,det,len(powers)])
        stamp('LP',i,log)
    return log

def compare_weight_maps():
    # Exercise the two independent orders of contraction before any endpoint IBP.
    data=fullterms('FAf',3,0)
    a,_=table(data,3,0)
    b,_=table_fast(data,3,0)
    assert set(a)==set(b)
    for key,v in a.items():
        assert v.coeffs()==b[key].coeffs(),key
    stamp('weight comparison',len(data),len(a))
    return dict(color='FAf',cut=3,det=0,source=len(data),matched=len(a))

def main():
    loops,angles=shapes()
    a=eik_check(loops)
    b=angle_check(angles)
    c=lp_check()
    data=dict(weights=compare_weight_maps(),loop=dict(x=.29,r=.37,b=2.37,orders=[16,26],cases=a),
        Kummer=dict(X=[.43,.31,.26],b=.127,cases=b),LP=c,LP_columns=['cut','E','detector_or_sum','powers'])
    (results/'v20rnagsp_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    main()

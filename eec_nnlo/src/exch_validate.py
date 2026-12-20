"""Independent Dirac check, azimuth against direct quadrature, and pole cancellation."""
from pathlib import Path
import json,ctypes,subprocess
import numpy as np
import sympy as s
import mpmath as mp
from singlet_born import matrices,invariants,sample
from exch_kernel import c40,c40_lit
from exch import ROOT, OUT, SRC

def trace(p):
    gamma=matrices(4)
    eta=np.array([1,-1,-1,-1])
    q=p.sum(axis=0)
    def contract(v):return np.einsum('a,aij->ij',eta*v,gamma)
    def square(v):return np.dot(v,eta*v)
    def current(j):
        def block(x):return gamma[:,None]@contract(x)@gamma[None,:]/square(x)
        k=q-p[0]-p[j]
        O=(block(q-p[j])-block(q-p[0]).swapaxes(0,1))/square(k)
        M=contract(p[0])@O@contract(p[j])
        w=max(np.linalg.norm(np.einsum('amij,a->mij',M,eta*k)),
              np.linalg.norm(np.einsum('amij,m->aij',M,eta*q)))/np.linalg.norm(M)
        return O,w
    A,w0=current(1)
    B,w1=current(3)
    adj=gamma[0]@B.conj().swapaxes(-1,-2)@gamma[0]
    p0,p1,p2,p3=map(contract,p)
    ans=0
    for a in range(4):
        for b in range(4):
            for m in range(4):
                z=p0@A[a,m]@p1@gamma[b]@p2@gamma[a]@p3@adj[b,m]
                ans+=eta[a]*eta[b]*eta[m]*np.trace(z)/16
    return ans.real,max(w0,w1)

def symbolic():
    a,b,c,d,h,f=s.symbols('a b c d h f')
    args=a,b,c,d,h,f
    assert s.factor(c40(*args)-c40_lit(*args))==0
    assert s.cancel(c40(*args)-c40(c,b,a,f,h,d))==0
    e,L,ld,lf,T0,T1=s.symbols('eps L ld lf T0 T1')
    k=s.Rational(2,3)
    uv=2*k/e
    vp=-k/e*(1+5*e/3)*(2+e*(2*L-ld-lf))
    pieces={'UV_tree':uv,'VP_two_sides':vp,'sum':uv+vp}
    check={k:{str(i):s.factor(s.expand(v*(T0+e*T1)).coeff(e,i)) for i in range(-1,1)} for k,v in pieces.items()}
    assert check['sum']['-1']==0
    assert s.expand(check['sum']['0']-k*(ld+lf-2*L-s.Rational(10,3))*T0)==0
    return check

def library():
    lib=ROOT/'build'/'exch_phi.so'
    lib.parent.mkdir(exist_ok=True)
    wrapper='''
#define EXCH_LIBRARY
#include "exch.cpp"
extern "C" void angular(double g, double A, double B, double m, double x, double *r) {
    long double z=(long double)g*m/(A*B);
    Node row{g,A,B,m,z,1-z};
    auto v=row.angle(x,1-x,x<z?-1:1);
    for(int i=0;i<4;i++)r[i]=v[i];
}
'''
    subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','-I'+str(SRC.parent),
                    '-o',str(lib),'-x','c++','-'],input=wrapper,text=True,check=True)
    fn=ctypes.CDLL(str(lib)).angular
    fn.argtypes=[ctypes.c_double]*5+[ctypes.POINTER(ctypes.c_double)]
    fn.restype=None
    return fn

def direct_angle(g,A,B,m,x):
    Z=g*m/(A*B)
    r=A*x
    p=A*(1-x)
    def calc(k,t):
        Y=B*((1-Z)*x+(1-x)*Z+2*mp.sqrt(Z*(1-Z)*x*(1-x))*mp.cos(mp.pi*t))
        cases=[(g,Y,B-Y,r,p,m),(B-Y,g,Y,p,m,r),(B-Y,p,m,g,Y,r),(B-Y,m,p,Y,g,r)]
        return c40_lit(*cases[k])
    return [mp.quad(lambda t:calc(k,t),[0,.5,1]) for k in range(4)]

def main():
    mp.mp.dps=32
    rows=[]
    for i in range(20):
        p=sample(i)
        args=invariants(p)
        guess=c40(*args)
        ref,w=trace(p)
        dev=abs(guess-ref)/(1+abs(ref))
        assert dev<1e-11 and w<1e-12
        rows.append(dict(seed=i,analytic=float(guess),direct=float(ref),normalized_dev=float(dev),ward=float(w)))
    fn=library()
    cases={}
    for values in [('.1','.3','.4','.2','.12'),('.1','.3','.4','.2','.45'),('.32','.23','.31','.14','.99')]:
        data=list(map(mp.mpf,values))
        buf=(ctypes.c_double*4)()
        fn(*map(float,data),buf)
        ref=direct_angle(*data)
        err=max(abs(x-y)/(1+abs(y)) for x,y in zip(buf,ref))
        assert err<mp.mpf('1e-12')
        cases[','.join(values)]=dict(analytic=list(buf),direct=ref,normalized_dev=err)
    result=dict(trace=rows,azimuth=cases,UV_VP=symbolic())
    print(max(x['normalized_dev'] for x in rows),max(x['ward'] for x in rows),max(v['normalized_dev'] for v in cases.values()))
    (OUT/'exch_validate.json').write_text(json.dumps(result,indent=2,default=str)+'\n')

if __name__=='__main__':
    main()

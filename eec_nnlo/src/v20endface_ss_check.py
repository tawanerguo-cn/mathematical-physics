"""Bare SS check without epsilon-expanded angular functions, HPLs or IBP.
High precision is used for symmetric finite differences and subtractions.
The reported quadrature deviations are convergence diagnostics, not bounds.
"""
from pathlib import Path
from functools import lru_cache
import json
import numpy as np
import sympy as s
from flint import ctx,arb
from endpoints import CF,F,_read
from v20endface import read,ROOT,e

def gamma_ratio(num,den):
    z=arb(1)
    for a in num:z*=a.gamma()
    for a in den:z/=a.gamma()
    return z

def raw(d):
    # Reconstruct the four tensor contributions by summing the three gluon
    # assignments before doing the exact x integral at fixed pair angle.
    x,y=s.symbols('x y')
    a,b,c=1-x,1-y,x+y-1
    H=1-d
    s1=s2=s3=0
    for i,j,k in [(a,b,c),(a,c,b),(b,c,a)]:
        s1+=H*k*(i*i+j*j)+2*k*k-2*d*i*j*k
        qa,qb,qc=[k*(2/H if k==q else 1) for q in (a,b,c)]
        s2+=y*y*qa+x*x*qb
        s3+=x*y*(qc-qa-qb)
    data=[]
    def cast(x):
        a,b=s.fraction(s.cancel(x))
        return arb(int(a))/int(b)
    for t in [s1,s1,s2,s3]:
        data.append({ij:cast(k) for ij,k in s.Poly(t,x,y).terms()})
    E=cast(d);H=1-E;M=1+2*H
    z=1-3*E
    h=1-2*E
    g=[]
    for i,j,k,r in [(z,z,H,arb(1)),(z,z,H+1,arb(1)),
                    (z-2,z,H+2,z*(z-1)/(2*(M+2))),(z-1,z-1,H+2,z*z/(2*(M+2)))]:
        start=r*gamma_ratio([k+i,k+j,2*k],[k,k,2*k+i+j])
        end=r*gamma_ratio([k+i+j,2*k],[k,2*k+i+j])
        g.append((i,j,k,start,end))
    dims={}
    for part in data:
        for i,j in part:
            pair=tuple(sorted((i,j)))
            if pair not in dims:
                a,b=h+i,h+j
                dims[pair]=a,b,gamma_ratio([a,b],[a+b]),2*arb(1).digamma()-a.digamma()-b.digamma()
    def eval_point(w,v):
        coef={k:c*w.hypgeom_2f1(a,b,a+b,abc=True) for k,(a,b,c,_) in dims.items()}
        zeta=w**(2*E)
        theta=v**(-E)
        ans=[]
        for idx,tab in enumerate(data):
            i,j,k,start,end=g[idx]
            if not d:angular=[(1+v)/6,(1+v/2)/5,arb(0),arb(1)/10][idx]
            else:angular=start*v.hypgeom_2f1(-i,-j,k)
            val=left=right=arb(0)
            for (a,b),num in tab.items():
                key=tuple(sorted((a,b)))
                val+=num*coef[key]
                if idx<=1:
                    left+=num*dims[key][2]
                    right+=num*(dims[key][3]-v.log())
            if idx<=1:
                y=(zeta*theta*angular*val-v*zeta*left*end-w*theta*right*start)/(w*v)
            else:y=zeta*theta*angular*val
            ans.append(y)
        return ans
    return eval_point

def quadrature(n,factor=6):
    pts,ws=np.polynomial.legendre.leggauss(n)
    d=s.Rational(1,10**11)
    funcs=[raw(t) for t in (-d,0,d)]
    vals=[[arb(0) for _ in range(4)] for _ in funcs]
    for u,b in zip(pts,ws):
        z=arb(float((1+u)/2))
        x=z**factor/2
        weight=z**(factor-1)*factor*arb(float(b))/4
        for v,w in [(x,1-x),(1-x,x)]:
            for fn,row in zip(funcs,vals):
                for i,value in enumerate(fn(v,w)):row[i]+=weight*value
    return [[float(c),float((b-a)*5*10**10),float((a+b-2*c)*5*10**21)]
            for a,c,b in zip(*vals)]

def logs():
    # The shifted-pole log and log^2 terms can be tested without the epsilon
    # derivative of the two-loop pure singlet semi-inclusive hard function.
    two=read('results/v20end_pair.json')['coefficients']['gluon_qq']
    k2=_read(read('results/v20endface_gluon.json')['K2g_CF_F_three'])
    k2+=sum(_read(t).coeff(CF).coeff(F)*e**int(k) for k,t in two.items())
    d1=_read(read('results/v20endface.json')['extra_h_convention_epsilon']['D1_shift2'][1])/CF
    A2=s.expand(k2*d1/8)
    A3=s.expand(_read(read('results/v20endface_ss.json')['SS_real_virtual'])/16)
    assert s.expand(A2+2*A3).coeff(e,-2)==0
    L2=A3.coeff(e,-2)
    L1=s.expand(-A2-2*A3).coeff(e,-1)
    assert L1==-s.Rational(2231,14400) and L2==s.Rational(49,480)
    return L1,L2

def run():
    data=read('results/v20endface_ss.json')
    ref=[[_read(data['finite'+str(k)]).coeff(e,j) for j in range(3)] for k in range(4)]
    ans={'logs_SS':list(map(str,logs())),'numeric_finite':{}}
    with ctx.workdps(92):
        for n in [14,22,34,46]:
            z=quadrature(n)
            err=max(abs(a-float(b)) for p,q in zip(z,ref) for a,b in zip(p,q))
            ans['numeric_finite'][str(n)]={'moments':z,'max_absolute_error':err}
            print(n,err,flush=True)
        assert err<1.e-9
    (ROOT/'results/v20endface_ss_check.json').write_text(json.dumps(ans,indent=2,allow_nan=False)+'\n',encoding='utf-8')

if __name__=='__main__':run()

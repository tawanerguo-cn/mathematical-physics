# SPDX-License-Identifier: GPL-3.0-or-later
"""Finite different-current qqQQ loop as rational functions times scalar functions.
See derivations/s4v3.md. Default scalar arguments are the six local pair masses.
"""
from functools import lru_cache
from pathlib import Path
from mpmath import mp
import json
ROOT=Path(__file__).resolve().parents[1]
pairs=('12','13','14','23','24','34')
perms=('1432','2431','1342','2341','3214','3124','4213','4123')
@lru_cache(None)
def blocks():
    raw=json.loads((ROOT/'results/s4v3_scalar.json').read_text())
    return [(r['label'],r['den'],[(tuple(m[:6]),m[6],m[7]) for m in r['num']]) for r in raw['rows']]

def moments_direct(a,b,S):
    # x=uv, y=u(1-v), z=1-u. One exact Feynman-parameter integral.
    def f(v,n):
        A=a*(1-v)+b*v
        B=S*v*(1-v)
        h=(B-A)/A
        if abs(h)<mp.sqrt(mp.eps):
            I=(1-h/2+h*h/3)/A
            U=(mp.mpf('0.5')-h/3+h*h/4)/A
        else:
            I=mp.log(B/A)/(B-A)
            U=(1-A*I)/(B-A)
        return (v*U,(1-v)*U,I-U)[n]
    return tuple(mp.quad(lambda t:f(t,n),[0,mp.mpf('0.5'),1]) for n in range(3))

def moments(a,b,S):
    # Only a fast evaluation formula. The actual three masters have no Gram poles.
    D=(S-a-b)**2-4*a*b
    if D<=mp.sqrt(mp.eps)*S*S:return moments_direct(a,b,S)
    with mp.extradps(10+int(max(0,-mp.log10(D/(S*S))))):
        r=mp.sqrt(D)
        u,v=2*a/(S-a-b+r),2*b/(S-a-b+r)
        C=(2*(mp.polylog(2,-u)+mp.polylog(2,-v))+mp.log(u)*mp.log(v)
           +mp.log(b/a)*(mp.log1p(v)-mp.log1p(u))+mp.pi**2/3)/r
        out=list(mp.lu_solve([[1,1,1],[b,a-S,-b],[b-S,a,-a]],[C,mp.log(a/S),mp.log(b/S)]))
    return tuple(+x for x in out)

def scalar(s12,s13,s14,s23,s24,s34,direct=False):
    """Ordered Re(F_f T_h^*), six lepton sum, local order (q,Qbar,Q,qbar)."""
    args=(s12,s13,s14,s23,s24,s34)
    with mp.extradps(20):
        a=list(map(mp.mpf,args))
        if min(a)<=0:raise ValueError('Positive interior invariants required')
        S=sum(a)
        s=dict(zip(pairs,a))
        def mass(i,j):return s[''.join(sorted([i,j]))]
        x={i:sum(mass(i,j) for j in '1234' if j!=i) for i in '1234'}
        d={'s'+k:v for k,v in s.items()}
        d.update({'s56':S})
        for i in '1234':d['t'+i]=S-x[i]
        for i,j in pairs:d['h'+i+j]=x[i]*x[j]-S*mass(i,j)
        if min(d.values())<=0:raise ValueError('Use one-sided limits at exceptional points')
        xm,ym,zm=(moments_direct if direct else moments)(s['12'],s['34'],S)
        tri={'mX':xm,'mY':ym,'mZ':zm,'i3m':-xm-ym-zm}
        @lru_cache(None)
        def li(v):return mp.polylog(2,1-v)
        def kernel(key):
            name,params=key.split(':')
            if name in tri:return tri[name]
            a1,b,*w=(d[k] for k in params.split(','))
            r=a1/b
            if name in ('l0','l1'):
                if r==1:return -1 if name=='l0' else -mp.mpf('.5')
                y=mp.log(r)/(1-r)
                return y if name=='l0' else (1+y)/(1-r)
            m,n=w
            if name=='lsm1':return li(r)+li(m/n)+mp.log(r)*mp.log(m/n)-mp.zeta(2)
            assert name in ('lsm1_2mh','lsm1_2mht')
            y=-li(m/b)-li(n/b)-mp.log(r)**2/2+mp.log(a1/m)*mp.log(a1/n)/2
            if name=='lsm1_2mh':y+=((a1-m-n)/2+m*n/b)*tri['i3m']
            return y
        powers=[[v**j for j in range(15)] for v in a]
        @lru_cache(None)
        def monomial(m):
            u=mp.one
            for i,j in enumerate(m):
                if j:u*=powers[i][j]
            return u
        out=mp.zero
        for name,den,numer in blocks():
            num=mp.fsum(c*monomial(m)/q for m,c,q in numer)
            out+=num*kernel(name)/mp.fprod(d[k]**n for k,n in den.items())
    return +out

def F(a,b,c,d,e,f):
    """Project-order (q,qbar,Q,Qbar) invariants. Same quantity as singlet_rv.sym()['F']."""
    v=dict(zip(pairs,(a,b,c,d,e,f)))
    def ordered(p):
        return scalar(*(v[''.join(sorted((p[int(i)-1],p[int(j)-1])))] for i,j in pairs))
    return mp.fsum(ordered(p) for p in perms)/64

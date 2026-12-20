"""Exact finite parts in the physical z and 1-z coordinates.
Modified weights include endpoint singularities. See derivations/audit3.md.
"""
from loc3_mom import (ivec,yint,basis,U,generate,admissible,TABLE,nlo,cache,s,P,Z)
from audit3_lp import D,read
import endpoints as e
import time,json

@cache(None)
def U_z(w):
    # y=sqrt(z), log(1-y)=log(1-z)-log(2)+o(1).
    a=U(w)
    for k in range(1,len(w)+1):
        if w[k-1]!=1:break
        a+=(-s.log(2))**k/s.factorial(k)*U(w[k:])
    return a.expand()

@cache(None)
def pole(m,w):
    """FP int y^m G(w;y)/(1-y²) dy, m integral."""
    if m<0:return pole(m+2,w)+yint(m,w)
    if m>1:return pole(m-2,w)-yint(m-2,w)
    return (-U_z((1,)+w)+(-1)**m*U_z((-1,)+w))/2

def nlo_fp(name,k):
    ans=0
    for key,(poly,l,i,j) in nlo.TABLE[name]['exact'].items():
        for n,p in enumerate(poly[::-1]):
            if not p:continue
            r=2*(n+k)+1-i
            c=s.Rational(4*p,l)
            for w,f in basis()[key].items():
                if key in ('g25','g39'):
                    ans+=c*f*ivec(w,r,(i+j)//2-k-n-2)
                else:
                    assert j in (0,2)
                    ans+=c*f*(pole(r,w) if j else yint(r,w))
    return s.expand(ans)

def local_fp(table,k):
    return s.expand(sum(-2*s.Rational(a,l)*P**(2*i)*Z**t*ivec(tuple(w),2*k+1+m-r,-k-2)
                   for w,i,t,(r,r1,r2),l,b in table for m,a in enumerate(b) if a))

def known(n,k):
    return (e.total(n)/(k+1)-e.v1(n)-(e.v0(n) if not k else 0)).expand()

def color(x,cf,ca,f):
    return x.expand().coeff(e.CF,cf).coeff(e.CA,ca).coeff(e.F,f)
def all_fp(k):
    d={name:nlo_fp(name,k) for name in ['Blc','Bnlc','BNf','Bqq']}
    d['BFF']=d['Blc']-2*d['Bnlc']
    for nm,ind in [('BFF',(2,0,0)),('Bnlc',(1,1,0)),('BNf',(1,0,1))]:
        diff=s.expand(d[nm]-color(known(2,k),*ind))
        print('NLO check',nm,diff,flush=True)
        assert diff==0
    if (0,0,0,0,1) not in admissible():generate(5,admissible())
    d.update({name:local_fp(table,k) for name,table in TABLE.items()})
    assert (d['A']-color(known(1,k),1,0,0)).expand()==0
    d['D3']=d['E20']+d['E11']+d['extra']
    d['F0']=2*(d['BFF']+2*d['Bqq']-d['H0'])-3*d['A']
    d['local']=d['D3']-s.Rational(10,9)*d['F0']
    V=read('abss_contact')['all_at_Q']
    d['V']=s.sympify(V['total'])/(k+1)-s.sympify(V['v1'])-(s.sympify(V['v0']) if not k else 0)
    v0=s.sympify(read('moments_contacts')['FFf']['V0'])
    d['C']=color(e.total(3)/(k+1)-e.v1(3),2,0,1)-(v0 if not k else 0)
    d['M_minus_2X']=d['C']-d['V']-d['local']-s.Rational(3,2)*d['BNf']
    d={n:s.expand(v) for n,v in d.items()}
    assert not any(y.has(s.I) for y in d.values())
    return d
def run():
    start=time.time()
    out={}
    raw={}
    for k in [0,1]:
        d=all_fp(k)
        raw[k]=d
        print(k,'elapsed',time.time()-start,'core',d['D3'].evalf(15),d['F0'].evalf(15),'residual',d['M_minus_2X'],d['M_minus_2X'].evalf(20),flush=True)
        out[str(k)]={n:dict(expr=str(v),decimal=str(v.evalf(46))) for n,v in d.items()}
    xdiff=(2*raw[1]['Bqq']-raw[0]['Bqq']).expand()
    print('Bqq difference',xdiff,xdiff.evalf(20))
    out['Bqq_contact_difference']=str(xdiff)
    (D/'audit3_fp.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()

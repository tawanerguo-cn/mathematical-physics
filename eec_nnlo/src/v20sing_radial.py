"""Exact first integration of the complete vector singlet RR at fixed recoil shape.

Uses the machine-readable Wick contractions of singlet_eik_wick.py. Rational inputs
give an exact rational function over Q. Its primitive is a finite sum of logarithms
and algebraic numbers. Pole multiplicities are retained, including the Jacobian.
"""
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from math import prod
from flint import fmpq as Q, fmpq_poly as Poly
from mpmath import mp
import json

ROOT=Path(__file__).resolve().parents[1]
RAW=json.loads((ROOT/'results/singlet_eik_wick.json').read_text(encoding='utf-8'))
r=Poly([0,1])
one=Poly([1])
def fraction(a):
    return mp.mpf(int(a.numerator))/int(a.denominator)

def sphere(x,y):
    g=1+x*x+y*y
    return (2*x/g,2*y/g,(1-x*x-y*y)/g)

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def ang(a,b):return sum((x-y)**2 for x,y in zip(a,b))/4

def shape(z,bx,cx,cy,kx,ky,L):
    """Rational stereographic directions, lambda=sqrt(1-e) in P rest frame."""
    A,B,C,K=(sphere(Q(i),Q(j)) for i,j in [(0,0),(bx,0),(cx,cy),(kx,ky)])
    D=tuple(-t for t in C)
    Z=ang(A,B)
    P=Z*(1-z)/(z*(1-Z))
    if not (0<P<1 and 0<L<1):raise ValueError('Need 0<Z<z and 0<L<1')
    H=1-P
    d=1-z*H
    e=1-L**2
    def shift(J):
        f=(1-L)**2*dot(J,K)/2-e/2
        w=ang(J,K)+L**2*(1-ang(J,K))
        V=tuple((x*L+y*f)/w for x,y in zip(J,K))
        assert dot(V,V)==1
        return V,w
    Cp,u=shift(C);Dp,v=shift(D)
    F=(1+r)*(1+d*r)
    S=z*H**2*r
    U=d*H*r*(1+r)
    W=H*(1+d*r)
    M=P*F
    # Each invariant below has been multiplied by F.
    real=(S,U*u*ang(A,Cp),U*v*ang(A,Dp),U*e*ang(A,K),
            W*u*ang(B,Cp),W*v*ang(B,Dp),W*e*ang(B,K),
            M*(1-e),M*e*ang(C,K),M*e*ang(D,K))
    born=(S,U*ang(A,C),U*ang(A,D),W*ang(B,C),W*ang(B,D),M)
    assert sum(real)==sum(born)==F
    # K is the gluon for qq measurements. For qg it is the unobserved antiquark.
    k=(U*e*ang(A,K),W*e*ang(B,K),M*e*ang(C,K),M*e*ang(D,K))
    return dict(z=z,P=P,H=H,d=d,F=F,e=e,real=real,born=born,k=k,
                directions=(A,B,C,K),L=L)

def permute(vec,order):
    n=len(order)
    d=dict(zip(combinations(range(n),2),vec))
    return tuple(d[tuple(sorted((order[i],order[j])))] for i,j in combinations(range(n),2))

def add_rows(rows):
    D=one
    for N,F in rows:D=(D//D.gcd(F))*F
    N=sum(n*(D//f) for n,f in rows)
    c=N.gcd(D)
    return N//c,D//c

def real_num(s):
    @lru_cache(None)
    def ip(i,j):
        return sum((p*(int(bool(i&1<<a) and bool(j&1<<b))+int(bool(j&1<<a) and bool(i&1<<b)))
                    for p,(a,b) in zip(s,combinations(range(5),2))),Poly([]))
    rows=[]
    for sign,m,sig,den in RAW['diagrams']:
        num=sum(c*prod(ip(m[i],m[j]) for i,j in term)
                for c,term in RAW['kernels'][','.join(map(str,sig))])
        rows.append((sign*num,8*prod(ip(i,i)/2 for i in den)))
    return add_rows(rows)

def ct_num(s,k):
    from singlet_born import numerator
    a,b,c,d,e,f=s
    def entry(t,b,c,d,e):
        return (t*numerator(a,b,c,d,e,f),a*f*(b+c+f)*(a+b+d))
    V,Q0=add_rows([entry(1,b,c,d,e),entry(-1,d,e,b,c),
                   entry(-1,c,b,e,d),entry(1,e,d,c,b)])
    i,j,m,n=k
    soft=-4*(b*j*n-c*j*m-d*i*n+e*i*m)
    return V*soft,Q0*i*j*m*n

def radial(shape,channel):
    """Return N,D for the dr density, including the multiplicity and RR/64."""
    order,mult={'same':((0,1,2,3,4),2),'cross':((0,2,1,3,4),4),
                'qg':((0,4,2,3,1),4)}[channel]
    rows=[real_num(permute(shape['real'],order))]
    if channel!='qg':
        N,D=ct_num(permute(shape['born'],order[:4]),[shape['k'][i] for i in order[:4]])
        rows.append((-N,D))
    N,D=add_rows(rows)
    w=mult*shape['H']**5*shape['P']*shape['e']/128
    N*=r**2*w
    D*=shape['F']
    n,d=add_rows([(N,D)])
    assert d[0]!=0 and n.degree()<=d.degree()-2
    return n,d

def residues(n,d,dps=80):
    """Poles are real and strictly negative. Evaluate a confluent Hermite primitive."""
    with mp.workdps(dps):
        c,factors=d.factor()
        roots=[]
        for p,k in factors:
            if p.degree()==1:
                roots.append((-fraction(p[0])/fraction(p[1]),k))
            else:
                assert p.degree()==2 and p[1]**2>4*p[0]*p[2]
                a,b,c0=map(fraction,[p[2],p[1],p[0]])
                v=mp.sqrt(b*b-4*a*c0)
                roots.extend([((-b+v)/(2*a),k),((-b-v)/(2*a),k)])
        assert all(u<0 for u,m in roots)
        # Taylor coefficients of N/D at a root, omitting that factor from D.
        def series(p,a,m):
            v=[mp.zero]*m
            for h in reversed(p.coeffs()):
                v=[v[0]*a+fraction(h)]+[x*a+y for x,y in zip(v[1:],v[:-1])]
            return v
        rows=[]
        for a,m in roots:
            u=series(n,a,m)
            v=series(d,a,2*m)[m:]
            w=[]
            for i in range(m):
                w.append((u[i]-mp.fdot(w,v[i:0:-1]))/v[0])
            rows.append((a,w[::-1]))
        residue=mp.fsum(w[0] for a,w in rows)
        total=mp.fsum(-mp.log(-a)*w[0]+mp.fsum(y*(-a)**(-k)/k for k,y in enumerate(w[1:],1))
                      for a,w in rows)
        return total,residue,rows

def examples():
    for z,b,c,h,g,k,L in [
            ('1/100','1/15','-1/3','1/5','1/4','-2/5','7/10'),
            ('37/100','1/2','1/5','-1/2','2/3','1/3','2/5'),
            ('1/2','1/2','1/3','2/3','-1/2','1/2','3/5'),
            ('99/100','2','-1/2','1/3','2/5','3/7','4/5'),
            ('1/2','1/4','-1/2','1/4','1/3','1/5','9999/10000')]:
        pars=[z,b,c,h,g,k,L]
        yield pars,shape(*map(Q,pars))

def run():
    data={'columns':['z','bx','cx','cy','kx','ky','lambda'],
          'scope':'Fixed shape RR averaged over the full energy ratio. No outer integration.',
          'normalization':'a^3 kappa stripped, dP dOmegaC/(4pi) de dOmegaK/(4pi)',
          'variable':'r=x/(1-P-x) in (0,infinity). Arrays are ascending powers.',
          'samples':[]}
    for pars,kin in examples():
        row={'parameters':pars,'P':str(kin['P']),'channels':{}}
        for ch in ('same','cross','qg'):
            n,d=radial(kin,ch)
            value,rem,rows=residues(n,d,135)
            test,_,_=residues(n,d,95)
            with mp.workdps(75):
                assert abs(rem)<mp.mpf('1e-68') and abs(test-value)<mp.mpf('1e-55')
                row['channels'][ch]=dict(value=mp.nstr(value,70),residue=mp.nstr(rem,6),
                    numerator=list(map(str,n.coeffs())),denominator=list(map(str,d.coeffs())),
                    degree=[n.degree(),d.degree()],poles=len(rows),
                    multiplicity=max(len(w) for a,w in rows))
                print(pars[0],ch,mp.nstr(value,14),n.degree(),d.degree(),len(rows),flush=True)
        data['samples'].append(row)
    (ROOT/'results/v20sing_radial.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()

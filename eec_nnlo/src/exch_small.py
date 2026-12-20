"""Leading power of the isolated identical-exchange vacuum-polarization piece."""
from collections import defaultdict
from pathlib import Path
import sympy as s
from abmom_exact import x,r,q,add,times,clean,pole,split,alph,outer,generate
import json
import numpy as np
import mpmath as mp
from scipy.special import spence
from exch_kernel import c40
from exch import points
OUT=Path(__file__).resolve().parents[1]/"results"

def finish(f):
    y=outer(clean(f))
    if y.free_symbols:
        known={(-1,):s.log(2)}
        for j in range(2,5): generate(j,known)
        repl={s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}
        y=s.expand(y.xreplace(repl))
    assert not y.free_symbols
    return y

def fixed():
    # w log w / v and Li2(B). Use B as the outer coordinate.
    beta=r
    out=defaultdict(int)
    add(out,{(1,):1},-2*(1-beta)*(1-beta**2))
    add(out,times({(1,):1},{(0,):1}),-4*beta*(1-beta))
    add(out,{(0,1):1},-2*(1+beta**2)*(1-beta))
    add(out,times({(0,1):1},{(0,):1}),-4*beta*(1+beta**2)/(1+beta))
    return finish(out)

def integrate(expr,symbols,extra=()):
    term=defaultdict(int)
    P=s.Poly(s.together(expr).as_numer_denom()[0],*symbols)
    den=s.together(expr).as_numer_denom()[1]
    assert not den.has(*symbols)
    for powers,coeff in P.terms():
        ins={():1}; pre={():1}
        for w,n in zip([(0,),(1,),(q,),*extra],powers[:-3]):
            for _ in range(n):ins=times(ins,{w:1})
        for w,n in zip([(0,),(1,),(1,0)],powers[-3:]):
            for _ in range(n):pre=times(pre,{w:1})
        acc=defaultdict(int)
        for a,m,g in split(x*coeff/den,x,alph):
            for w,c in ins.items():add(acc,pole(a,m,w),g*c)
        add(term,times(acc,pre))
    return finish(term)

def exact():
    X,Y,L,R,S,T=syms=s.symbols('X Y L R S T')
    A=1-x; B=x*(1-r); C=x*r; v=x; u=1-C
    w=A+C; k=(1+B**2)/(2*u*v); Z=(1-r)/u
    lz=S-L
    H=-2+(2*Z-1)*(u/v+v/u)-2*k*lz
    HD=(L-1)*H+(2*u*Z/v-2*k)*lz-k*lz**2
    HEv=(-w+2*r*(1-R))/v+k*(s.zeta(2)-2*T)
    W=A*B+A*C+B*C
    P=W*H
    V=2*(2*A*v*Y+B*w*(X+S))*H+2*(W-2*A*B)*HD-4*A*C*HEv
    p=integrate(P,syms)
    print('p',p,p.evalf(30),flush=True)
    fixed_part=fixed()
    print('fixed',fixed_part,fixed_part.evalf(30),flush=True)
    j=s.expand(integrate(V,syms)+fixed_part)
    print('j',j,j.evalf(30),flush=True)
    b=s.expand(-p/2)
    c=s.expand(-(j-10*p/3)/3)
    print('b,c',b,c,c.evalf(30),flush=True)
    return p,j,b,c

def collinear_identity():
    A,C,D,J,h=s.symbols('A C D J h',positive=True)
    B=1-A-C; E=1-D-J
    H=s.factor(s.limit(h*h*c40((1-h)*A,(1-h)*B,(1-h)*C,h*D,h*E,h*J),h,0))
    u=1-C;v=1-A;w=A+C;k=(1+B**2)/(2*u*v);Z=B/(u*v);X=B/v;Y=B/u
    assert s.cancel(H-(-2-D/J-J/D+(X+k*v)/J+(Y+k*u)/D-k*B/(D*J)))==0
    R=D+J
    assert s.cancel(H+((R-X)*(R-k*v)/(J*R)+(R-Y)*(R-k*u)/(D*R)))==0
    gram=4*A*J*C*D-(A*J+C*D-B*E)**2
    def ellipse(x,y,a,b,z):
        t=x/a
        return (a*b)**2*(4*z*(1-z)*t*(1-t)-(y/b-z-(1-2*z)*t)**2)
    assert s.cancel(gram-ellipse(A,C,1-J,1-D,E/((1-J)*(1-D))))==0
    assert s.cancel(gram-ellipse(D,J,u,v,Z))==0
    assert s.cancel(gram-ellipse(E,J,w,v,C/(w*v)))==0
    return H

def angular(A,C):
    B=1-A-C
    u=1-C;v=1-A;w=A+C;k=(1+B**2)/(2*u*v);Z=B/(u*v)
    pj=C/(w*v)
    pd=A/(w*u)
    def phid(t):
        return -2+(2*Z-1)*v/u-mp.sign(t-Z)*u/v+(1+mp.sign(t-Z))*k/t
    def phie(t):
        return w*((1/v-k/(1-w*t))*mp.sign(t-pj)+(1/u-k/(1-w*t))*mp.sign(t-pd))
    def direct(t,axis):
        y=pj if axis else Z
        def body(f):
            J=v*(y+(1-2*y)*t+2*mp.sqrt(y*(1-y)*t*(1-t))*mp.cos(mp.pi*f))
            D=1-w*t-J if axis else u*t
            return -2-D/J-J/D+(B/v+k*v)/J+(B/u+k*u)/D-k*B/(D*J)
        return mp.quad(body,[0,.5,1])
    phi_dev=max(abs(fn(t)-direct(t,i)) for i,fn in enumerate((phid,phie))
                for t in map(mp.mpf,['.143','.453','.876']))
    L=mp.log(Z)
    H=-2+(2*Z-1)*(u/v+v/u)-2*k*L
    HD=(mp.log(u)-1)*H+(2*u*Z/v-2*k)*L-k*L**2
    def he(v):
        X=B/v
        return ((w*(mp.log(w)-1)+2*(1-X)*(1-mp.log(1-X)))/v+
                k*(-mp.zeta(2)-mp.polylog(2,B)+2*mp.polylog(2,X)))
    HE=he(u)+he(v)
    ref=[mp.quad(phid,[0,Z,1]),mp.quad(lambda t:phid(t)*mp.log(u*t),[0,Z,1]),
         mp.quad(lambda t:phie(t)*mp.log(w*t),sorted([0,pd,pj,1]))]
    ans=[H,HD,HE]
    dev=max(abs(a-b) for a,b in zip(ref,ans))
    return dict(exact=ans,direct=ref,phi_dev=phi_dev,integrated_dev=dev)

def simplex(n):
    def grid(n):
        x,w=np.polynomial.legendre.leggauss(n)
        t=(x+1)/2
        h=t**4/2
        wt=t**3*w
        return np.r_[h,1-h],np.r_[1-h,h],np.r_[wt,wt]
    x,xc,w0=[i[:,None] for i in grid(n)]
    r,rc,w1=grid(n)
    A=xc; B=x*rc; C=x*r; v=x; u=A+B
    w=A+C; k=(1+B**2)/(2*u*v); Z=rc/u
    L=np.log(Z)
    H=-2+(2*Z-1)*(u/v+v/u)-2*k*L
    HD=(np.log(u)-1)*H+(2*u*Z/v-2*k)*L-k*L**2
    HEv=(w*(np.log(w)-1)+2*r*(1-np.log(r)))/v+k*(-np.pi**2/6-spence(w)+2*spence(r))
    W=A*B+A*C+B*C
    P=W*H
    V=2*(2*A*v*np.log(A)+B*w*np.log(B))*H+2*(W-2*A*B)*HD-4*A*C*HEv
    p=np.sum(w0*w1*x*P)
    j=np.sum(w0*w1*x*V)
    return dict(p=p,j=j,b=-p/2,c=-(j-10*p/3)/3)

def main():
    mp.mp.dps=44
    H=collinear_identity()
    p,j,b,c=exact()
    assert s.expand(b-s.Rational(8011,1728)+43*s.pi**2/72-s.zeta(3))==0
    result=dict(meaning='z C_X = (4/3) b log z + c + o(1), CF (CA-2 CF) TF nf stripped, mu=Q.',
                collinear=H,exact=dict(p=p,j=j,b=b,c=c),decimal=dict(b=b.evalf(42),c=c.evalf(42)))
    tests={}
    for i,t in enumerate([('.2','.3'),('.37','.55'),('.045','.19')]):
        a=angular(*map(mp.mpf,t))
        print(t,a['phi_dev'],a['integrated_dev'],flush=True)
        assert max(a['phi_dev'],a['integrated_dev'])<mp.mpf('1e-32')
        tests[','.join(t)]=a
    result['angular']=tests
    result['simplex']={n:simplex(n) for n in [12,24,48,72,96]}
    print(result['simplex'][96],flush=True)
    assert abs(result['simplex'][96]['c']-float(c))<1e-11
    b=mp.mpf(str(b.evalf(45)))
    grid={}
    for n in (32,48,60):
        rows=points(['0.001','0.0001','0.00001','0.000001'],n,6)
        check={}
        for z,y in rows.items():
            t=mp.mpf(z)
            check[z]=dict(zB=t*y['B'],zB_NLO_error=t*y['B_abs_dev'],zC_minus_log=t*y['C']-4*b*mp.log(t)/3)
        print(n,check['0.000001']['zC_minus_log'],flush=True)
        grid[n]=check
    result['full_four_body_n_power6']=grid
    (OUT/'exch_small.json').write_text(json.dumps(result,indent=2,default=str)+'\n')
if __name__=='__main__':
    main()

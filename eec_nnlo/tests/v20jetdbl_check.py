"""Independent checks of the tensor contraction, Cauchy transform and full rays."""
import itertools as it
import json
import mpmath as mp
import sympy as sy
from v20jetdbl import read,results,contract,J,mix,projected,colors,selected
from v20jetdbl_fast import compute
from v20jetdbl_exact import layers,assemble
from v20mzv import MZV

def mp_eval(f,b):
    return mp.fsum(mp.mpf(str(q.p))/int(q.q)*b**j for j,q in enumerate(f.coeffs()))

def cauchy(a,d,z,b):
    """Integrate the angular hypergeometric average on the two radial pieces."""
    def g(x):
        return x**(a-1+4*b)/(1+z*x)**(d+8*b)+x**(d-a+4*b)/(x+z)**(d+8*b)
    def lo(x):
        return g(x)*mp.hyp2f1(1,1-b,1+b,x)
    # Gauss connection at x=1, with the singular power subtracted exactly.
    def hi(y):
        return (g(1-y)*(1-y)**(-b)-g(1))*y**(2*b-1) if y else mp.mpf(0)
    half=mp.mpf('.5')
    L=mp.quad(lo,[0,half])
    A=mp.quad(lambda y:g(1-y)*mp.hyp2f1(1,1-b,2-2*b,y),[0,half])
    B=mp.quad(hi,[0,half])+g(1)*half**(2*b)/(2*b)
    return b*z**(a-1+4*b)*(L+b*A/(2*b-1)+mp.gamma(1+b)*mp.gamma(1-2*b)*B/mp.gamma(1-b))

def bases(z,b):
    if z>1:
        B,J,H=bases(1/z,b)
        return B,H,J
    x=z/(1+z)
    B=b*mp.beta(4*b,4*b)
    H=mp.gamma(1+b)**2*mp.gamma(1+4*b)*mp.gamma(1-4*b)*5/(4*mp.gamma(1-3*b)*mp.gamma(1+5*b))
    y=mp.mpf(0);w=mp.mpf(0)
    for r,f,a,c in ((0,B,B,0),(4,0,3*H/5,H)):
        u,v=a,c
        y+=x**(r*b)*a;w+=x**(r*b)*c
        for n in range(1,140):
            t=b*(-f-3*u+v)/(n+(r-4)*b)
            s=b*(-4*u+3*t)/(n+(r+1)*b)
            u+=s;v+=t
            y+=x**(n+r*b)*s;w+=x**(n+r*b)*t
    return B,y,w

def check_j():
    mp.mp.dps=38
    b=mp.mpf('0.0005')
    E={};T,_=mix(read(),(0,1,2,4))
    tests=sorted({(a,d)for (_,_,a,d,pole)in T if pole})
    for z in [mp.mpf('.25'),mp.mpf('2.5')]:
        B=bases(z,b);errs=[]
        for a,d in tests:
            got=mp.fsum(mp_eval(c,b)*B[t]*z**i*(1+z)**j for (t,i,j),c in J(a,d).items())
            ref=cauchy(a,d,z,b)
            errs.append(abs(got-ref))
        E[str(z)]=mp.nstr(max(errs),8)
    print('Cauchy',len(tests),E,flush=True)
    assert max(map(float,E.values()))<1.e-16
    return dict(b=str(b),num_per_point=len(tests),max_abs_error=E)

def check_tensor():
    import numpy as np
    from scipy.special import roots_jacobi,hyp2f1
    def jac(N,u,axis):
        t,w=roots_jacobi(N,u,u)
        shape=[1,1,1];shape[axis]=N
        return t.reshape(shape),(w/sum(w)).reshape(shape)
    b=.007
    t,a=jac(27,b-.5,0);u,c=jac(7,b-.5,1);w,d=jac(7,b-1,2)
    versions={selected(col,J,X,D,1) for (k,J),P in read().items() for col,i,X,D,n,q in P}
    rows={T[-1]for T in versions if T}
    worst=0.
    for p,Q,D,l in [(.4,1.8,.75,.22),(1.85,.22,.87,.45)]:
        tau=np.sqrt(p)
        x=u*np.sqrt(D);z=t*np.sqrt(Q)
        m=np.sqrt(Q*D)*(u*t+w*np.sqrt((1-t*t)*(1-u*u)))
        Y=D+l*l*Q+2*l*m
        ds=[Y+1/p+2*(x+l*z)/tau,Q+1/p+2*z/tau,
            Y+p-2*tau*(x+l*z),Q+p-2*tau*z,D+(1-l)**2*Q-2*(1-l)*m]
        A=hyp2f1(1,1-b,1+b,min(p,Q)/max(p,Q))/max(p,Q)
        for row in rows:
            direct=np.sum(a*c*d*np.prod(np.broadcast_arrays(*(q**n for n,q in zip(row,ds))),axis=0))
            approx=sum(float(mp_eval(co,b))*p**i*l**j*Q**m*D**n*A**e for (i,j,m,n,e),co in contract(row).items())
            worst=max(worst,abs(approx/direct-1))
    print('tensor',len(rows),worst,flush=True)
    assert worst<4.e-10
    return dict(b=b,rows=len(rows),points=2,max_relative_error=float(worst))
def toy():
    # x0^-1*H^-2, represented with the numerator AB cancelling both triples.
    P=[]
    for e,f in it.product(((0,1),(0,2),(1,2)),((0,1),(0,3),(1,3))):
        X=[(e+f).count(j)-int(j==0)for j in range(4)]
        D=[int(g==e)+int(g==f)for g in [(0,2),(0,3),(1,2),(1,3),(2,3)]]
        P.append([4,0,X,D,1,1])
    T,cnt=projected({(2,()):P})
    Z=MZV(7);st=layers(Z,(1,0,3,2))
    vals={(2,(),4):compute(T,(2,(),4),st,Z)}
    got=assemble(T,cnt,vals,'check')['values']
    b=sy.Symbol('b')
    # 8 exp(-3g b) Gamma(1+b) Gamma(-2b)/(1+b) B(2+4b,3+4b) Gamma(4+5b)/Gamma(6+7b)
    R=-4/(1+b)*sy.rf(1+4*b,1)*sy.rf(1+4*b,2)/sy.rf(1+8*b,4)*sy.rf(1+5*b,3)/sy.rf(1+7*b,5)
    S=sum(sy.diff(R,b,j).subs(b,0)*b**j/sy.factorial(j) for j in range(3))*(1+sy.zeta(2)*(1+4+16+16-64+25-49)*b**2/2)
    ref=[sy.expand(S).coeff(b,j+1)if j>=-1 else sy.S.Zero for j in range(-6,2)]
    print('toy',got,list(map(str,ref)),flush=True)
    assert all(sy.expand(sy.sympify(t)-v)==0 for t,v in zip(got,ref))
    return dict(values=got)

def saved():
    tab={}
    for c in [4,0,1,2]:
        stem='v20jetdbl_'+colors[c]
        source=results/(stem+'.json');reverse=results/(stem+'_reverse.json')
        if c!=4 and not reverse.exists():continue
        a,b=(json.loads(t.read_text(encoding='utf8'))for t in (source,reverse))
        assert a.pop('order')!=b.pop('order')and a==b
        if c==4:assert a['omitted']==0 and sum(z['records']for z in a['terms'])==1071
        for i,t in enumerate(a['values']):
            assert not sy.expand(sum(sy.sympify(z['values'][i])for z in a['terms'])-sy.sympify(t))
        tab[colors[c]]=dict(total=sum(z['records']for z in a['terms']),omitted=a['omitted'],equal_exactly=True)
    print('matched',tab,flush=True)
    return tab

if __name__=='__main__':
    out=dict(tensor=check_tensor(),toy=toy(),cauchy=check_j(),reverse=saved())
    (results/'v20jetdbl_checks.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

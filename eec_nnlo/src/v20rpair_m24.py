"""All-P closed RR m=2 subset supported on a single hard mask 24.

The variable P is the order before the (1+x)^(-3-4b) convolution.
Gamma ratios and rational coefficients below are for U_P in the face note.
"""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(950)
from v20rpair_run5 import *
from functools import lru_cache
from math import comb
import sympy as sp
P,b=sp.symbols('P b')
@lru_cache(None)
def K(t,j):
    return sp.rf(1+j*b,t-1)
@lru_cache(None)
def L(t,j):
    return sp.rf(P+j*b,t)
def selected(c):
    import re
    pattern=re.compile(r'^[013] (3 )*(5 |6 |7 )+24 ')
    with source(c).open('r',encoding='ascii')as f:
        for x in f:
            if not pattern.match(x):continue
            z=tuple(map(int,x.split()))
            E=tuple(u for u in z[1:7]if u)
            if E[-1]!=24:continue
            m=z[7:17]
            assert z[17:20]==(0,0,0) and z[20]==3 and E.count(24)==1
            assert m[-1]==0 and sum(m[3:9])==1
            assert (4+sum(m[:3])-len(E)+1)==2
            cf=sum(sp.Rational(t,32*24)*b**k for k,t in enumerate(z[21:]))
            yield E,m,cf,x
def terms(E,m):
    hard=(m.index(1,3)-3)%3
    # r=power of X, u=number of explicit p factors, U,V extra F,G powers
    if hard<2:links=[(0,0,int(hard==0),int(hard==1),1)]
    else:links=[(0,0,0,0,P-2+2*b),(0,1,0,0,1),(1,0,0,0,1+2*b)]
    for r,u,U,V,c in links:
        common=K(0,1)*L(-3,-2)/(2*K(3,4)*K(3,2)*L(-1-r,0)*K(r-1,-2))
        for e in range(min(m[0],u)+1):
            a=c*common*(-1)**e*comb(m[0],e)
            for k,j5,j6,t,c1 in inner((m[0]-e,m[1],m[2])):
                g0=j5+U;g1=j6+V
                z=(u-e,t[1],t[2])+(0,)*7
                for s0,s1,(D3,D5,D6,D7),h,c2 in powers(E,z,(0,0,0)):
                    assert h==((8,1),)
                    f=a*c1*sp.Rational(str(c2))*L(g0,3)*L(g1,3)
                    w=-3-u-k+D3
                    # Gamma(-P-w-b) by reflection, suppressing a common (-1)^P
                    f*=sp.Integer((-1)**(w+1)) / (b*L(w+1,1))
                    if D7:
                        R=g0+g1-w-D5
                        f*=K(g0-w-D5,2)/K(g0-w,2)*L(D7+w,1)*K(R-D7-w,4)/L(R,5)
                        yield 3,f
                    else:
                        assert D5 and D6
                        f*=L(D5+w,1)*K(g0-D5-w,2)/L(g0,3)
                        f*=L(D6+w,1)*K(g1-D6-w,2)/L(g1,3)
                        yield 1,f
def table():
    out={}
    for c in (0,1,3):
        D=defaultdict(list);k=0
        for E,m,v,_ in selected(c):
            k+=1
            for typ,z in terms(E,m):D[typ].append(v*z)
        A={j:sp.factor(sp.Add(*v))for j,v in D.items()}
        print('rows',c,k,{j:len(v) for j,v in D.items()},flush=True)
        print('rational',A,flush=True)
        out[c]=A
    return out
def numeric(A,n):
    from v20rvjet_rat import gamma,reg,R,b as gb
    def poly(x):
        return Poly([Q(str(u))for u in reversed(sp.Poly(x,b).all_coeffs())])
    out=defaultdict(list)
    for j,W in A.items():
        for m in range(2,n+1):
            num=[(m,-2),(m,j),(1,1),(1,1),(1,-1),(n,3),(3,4)]
            den=[(m,0),(m,j+2),(1,2),(1,-2),(n+3,7)]
            if j==1:num.extend([(1,2)]*2);den.append((1,4))
            h,g=gamma(num,den)
            u,v=sp.fraction(sp.cancel(W.subs(P,m)))
            f=h*R(poly(u),poly(v))*(-1)**m
            for k in range(n-m):f*=(-3-k-4*gb)/(k+1)
            assert f.val()>=-6
            poles=f.series(0)
            z=reg(g)
            for k in range(-6,-1):
                out[k].append(sum(z[a]*poles.get(k-a,0)for a in range(5)))
    return {k:sp.expand(sum(x))for k,x in out.items()}
def old(c,n):
    # Compare against the earlier Schur-complement projection restricted to
    # this subset. Only w=n-2 can occur.  No support index is used here.
    exe=build/'v20rpair5.exe'
    if not exe.exists():
        subprocess.run(['g++','-O3','-std=c++17','-DV20RPAIR_N5',
                        'src/v20rpair_proj.cpp','-o',exe,'-lgmp'],check=True)
    p=build/f'v20rpair_m24_{c}_{n}.out'
    if not p.exists():
        w=n-2
        inp=build/f'v20rpair_m24_{c}_{n}.txt'
        f=factorial(n-1)
        with inp.open('w',encoding='ascii')as z:
            T=expansion2(n,w)
            print(n,len(T),file=z)
            for (i,l,j,t,e),v in T.items():
                print(w,i,l,j,t,*e,*padded(v*f),file=z)
            for E,m,h,_ in selected(c):
                coeff=sp.Poly(32*f*h,b)
                val=[int(coeff.nth(i))for i in range(8)]
                assert sp.expand(sum(a*b**i for i,a in enumerate(val))-coeff.as_expr())==0
                print(c,*E,*([0]*(6-len(E))),*m,0,0,0,w,*val,file=z)
        tmp=p.with_suffix('.part')
        subprocess.run([exe,inp,str(c),tmp,build/'v20rpair_axis.txt'],check=True)
        tmp.replace(p)
    return {1+2*sev:act(n,T,sev)for sev,T in enumerate(parse(n,p)) if T}
def explicit(c,N):
    from sympy import Rational as R,harmonic as H
    K=R(2*(N-1),N*(N+1)*(N+2))
    L=K*R(N-2,2)
    V=K*(6*H(N-1)-3+4*H(2)-7*H(N+2))
    V-=sum(R(v,N+i)*(H(N-1+i)-H(i+1)+H(N-2))for i,v in enumerate((-1,4,-3)))
    return {-3:K/2 if c==1 else 0,-2:{0:-(5*K+7*L)/24,1:-7*K/3+L/2+V/2,3:K/4-7*L/12}[c]}
def main():
    W=table()
    obj={'R':W,'checks':{}}
    for c,A in W.items():
        for n in range(2,6):
            refs=old(c,n)
            for j in (1,3):
                y=numeric({j:A.get(j,sp.S.Zero)},n)
                v=refs.get(j,{})
                diff={k:sp.expand(x-v.get(k,0))for k,x in y.items()}
                assert not any(diff.values()),(c,j,n,y,v,diff)
                obj['checks'][f'{c},{j},{n}']=y
            K0=explicit(c,n)
            for k in range(-6,-1):
                v=sum(sp.rf(p+2*b,n-p)*sum(b**int(j)*y for j,y in obj['checks'][f'{c},{m},{p}'].items())
                      /factorial(n-p)for p in range(2,n+1)for m in (1,3))
                assert sp.expand(v).coeff(b,k)==K0.get(k,0),(c,n,k,v,K0)
    path=results/'v20rpair_m24.json'
    path.write_text(json.dumps(obj,default=str,indent=2)+'\n',encoding='utf8')
    print('verified',len(obj['checks'])*5,flush=True)
if __name__=='__main__':main()

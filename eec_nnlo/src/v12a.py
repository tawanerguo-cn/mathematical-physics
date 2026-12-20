"""Weighted A40 with both I-side iterations and an explicit physical pole."""
from v10a_split import lines,sp,ROOT
from functools import lru_cache
import json
import mpmath as mp

@lru_cache(None)
def tensor():
    edges=sp.symbols('s12 s13 s14 s23 s24 s34')
    B,C=sp.symbols('B C')
    env={str(k):k for k in edges}
    for key,expr in lines('A40'):
        if key in ('s134','s234'):env[key]=B if key=='s134' else C
        else:env[key]=eval(expr,{'__builtins__':{},'R':sp.Rational},env)
    return edges,B,C,env['wt']

def proof():
    edges,B,C,F=tensor()
    a,g,u,k,d,h=edges
    P=sp.expand(F.subs({u:B-h-g,k:C-h-d}))
    assert sp.cancel(P.coeff(h,0)-2*g*d*(a+B+C)*(1-g/B-d/C)**2)==0
    # Check all h^n, n>=1 via g<=B,d<=C,h<=min(B,C)
    rows=[]
    for term in sp.Add.make_args(P):
        E=term.as_powers_dict()
        if E[h]==0:continue
        m=max(0,-E[g]-E[B]);n=max(0,-E[d]-E[C])
        if m+n>E[h]-1:assert term==2*a**3*h**2/(B*C)
        rows.append(int(E[h]))
    z,b,c,A=sp.symbols('z b c A')
    f=F.subs({B:g+u+h,C:d+k+h})
    def sub(*v):return f.subs(dict(zip(edges,v)),simultaneous=True)
    R=sub(z*A,b,(1-z)*A,z*c,0,(1-z)*c)/(b*((1-z)*c)**2)
    tree=(b*b+c*c+2*A*(A+b+c))/(b*c)
    assert sp.cancel(R-(1+z*z)/(1-z)*tree)==0
    t,q=sp.symbols('t q')
    K=sub(A,t*b,b,t*q,c,t*h)
    assert sp.cancel(K.subs(t,0))==0
    assert sp.cancel(K.diff(t).subs(t,0)/(b*c*h*h)-2*tree/h)==0
    ell=sub(A,b,t*q,c,t*b,t*h)
    assert sp.cancel(ell.subs(t,0))==0
    assert sp.cancel(ell.diff(t).subs(t,0)/(b*b*h*h)-2*c*tree/(b*h))==0
    from v10a_split import a40
    assert a40()
    return dict(n_monomials=len(rows),highest_h=max(rows),collinear_r_l=str(sp.factor(R)),soft_K='2 A30 / (t^2 h)',gg_residual=0)

@lru_cache(None)
def wt():
    e,B,C,F=tensor()
    return sp.lambdify((*e,B,C),F,'mpmath',cse=True)
def T(a,b,c):
    return 2*a*(b*b+c*c+2*a)/((a+b)*(a+c)*(b+c))
def SD(g,h,v):
    S=g+h+v
    return 2*v/(g*h)+((v*h+h*h)/g+g*v/h+5*S/2+h/2)/(S*S)
def axis(g,h,v,a,k,d):
    S=g+h+v
    q=h/(g+h)
    rho=mp.sqrt(1+4*q*(1-q)*g*h/(v*S))
    A=(1+rho+h*(1+rho-2*q)/(g+v))/2
    C=(1-rho+g*(1-rho-2*q)/(h+v))/2
    return A*a+q*k+C*d
def kernel(S,x,eta,y,phi):
    """Return h times four-body term, two iterations, spin mode and physical pole."""
    L=1-S;h=S*eta;b=S-h;u=1-x
    a=L*(1-eta)*(1-y);g=b*x;v=b*u
    D=u*y+x*eta*(1-y)+2*mp.sqrt(x*u*eta*y*(1-y))*mp.cos(phi)
    d=L*D;k=L-a-d
    Xi=a+b;Xk=g+k+h;Xl=v+d+h
    W=1-a*a/(Xi*L)-g*g/(Xi*Xk)-v*v/(Xi*Xl)-k*k/(Xk*L)-d*d/(Xl*L)-h*h/(Xk*Xl)
    f=wt()(a,g,v,k,d,h,S,k+d+h)*W/(h*g*d)
    A=axis(g,h,v,a,k,d);U=axis(v,h,g,a,d,k)
    it1=h*SD(g,h,v)*T(A,S,L-A)
    it2=h*SD(v,h,g)*T(U,S,L-U)
    spin=8*a*a*x*u*mp.cos(2*phi)/((a+S)*L*(1-a))
    z=L/(L+S*(u+x*eta))
    pole=h*(1+z*z)/(1-z)*T(v/(1-z),g,h/(1-z))/d
    return f,it1,it2,spin,pole
def soft(S,q,y,phi):
    L=1-S
    M=y+q*(1-y)+2*mp.sqrt(q*y*(1-y))*mp.cos(phi)
    U=T(L*(1-y),S,L*y)
    V=T(L/(1+q),S,L*q/(1+q))
    return 2*L*((y/M-1)*U-q*V/((1+q)*M))
def probes():
    import numpy as np
    from v11a import make,centre,combine,s
    from v9a_poles import SD as original
    from v6ab_probe import inspect
    rng=np.random.default_rng(12011)
    errors=[]
    for _ in range(128):
        eta=rng.uniform(.003,.18)
        p=make(rng.uniform(.1,.85),rng.uniform(.1,.9),.2704*eta,rng.uniform(-3,3))[0]
        p[1,:3]=rng.normal(size=3)
        p[1,:3]*=p[1,3]/np.linalg.norm(p[1,:3])
        i,r,j,k,l=p;I,K=combine(i,j,k)
        phi=np.arctan2(K[1],K[0])-np.arctan2(r[1],r[0])
        y=(1+r[2]/r[3])/2
        F,B,C,_,_=map(float,kernel(.2704,.43,eta,y,phi))
        pred=np.array([-F,B,C])*original(i,j,k)/(16*.2704*eta)
        raw=inspect(5,10,p=centre(p))[2][0,0]
        ref=np.array([raw[1],raw[15]+raw[67],raw[16]+raw[68]])
        errors.append(abs(pred-ref)/(1+abs(pred)+abs(ref)))
    err=np.max(errors,axis=0)
    assert max(err)<1.e-9,err
    return dict(n=len(errors),callbacks=[[1],[15,67],[16,68]],errors=err.astype(float).tolist())
def rays():
    m=mp.mpf
    out={}
    with mp.workdps(90):
        for name in ('gg','Ksoft','r_l','r_l_gg','S_gg','L_gg','l_wedge','l_soft'):
            q=[]
            for n in (3,6,9,12,15):
                t=m(10)**(-n)
                S,x,eta,y,phi=map(m,['.31','.44','.07','.37','.54'])
                if name=='gg':eta=t
                if name=='Ksoft':x=t;eta=t/5
                if name in ('r_l','r_l_gg'):
                    if name=='r_l_gg':eta=t
                    y=x*eta/(1-x+x*eta);phi=mp.pi+t
                if name=='S_gg':S=t;eta=t**3
                if name=='L_gg':S=1-t;eta=t**3
                if name=='l_soft':x=1-t;eta=x*t/3
                if name=='l_wedge':x=1-t;eta=t*t
                f,b,c,u,p=kernel(S,x,eta,y,phi)
                D=(1-x)*y+x*eta*(1-y)+2*mp.sqrt(x*(1-x)*eta*y*(1-y))*mp.cos(phi)
                scale=x*(1-x)*(1-S)
                bare=scale*(f-b-c-u);reg=bare-scale*p
                q.append([n,float(D),float(bare),float(reg),float(reg*mp.sqrt(D)),float(reg-(soft(S,eta/(x*(1-x)),y,phi) if x>=.5 else 0))])
            out[name]=q
    return out
if __name__=='__main__':
    info=dict(symbolic=proof(),direct=probes(),columns=['n','D','bare','regular','sqrtD_regular','subtracted'],rays=rays())
    print(info)
    (ROOT/'results/v12a.json').write_text(json.dumps(info,indent=1)+'\n')

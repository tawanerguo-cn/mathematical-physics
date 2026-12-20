"""Direct proof of the variable map, a second order for G, and old-chart quadrature."""
from v20edgeG import G,modes,candidate,results,sy as s,json,value as valueG
from v20edgeH_exact import value as valueH
def identities():
    y,r,a0,s0,v=s.symbols('y r a s v',positive=True)
    A=1+a0;B=1+s0;X=A+s0;K=X+A*r;P=K+A*y
    Z=X+A*r*v;S=B+y+r
    L=B+r;c=y*r*A**2/(P*X)
    q=y*s0*K/(P*X)
    alpha=[X*L/(B*K),X/B,X*(B+A*r)/(B*K)]
    ds=[x*(1-v)+v for x in alpha]
    R=q*v*ds[2]**2/((1+c*v)*ds[0]*ds[1])
    W=y*(1+c*v)/(s0*S**4*K**2*B*v)
    T=X*K/(a0*Z);t=T-1
    f=s0/T;g=A*y/(a0*T);l=A*r*v/X;j=B*v/(X*(1-v))
    T,t,f,g,l,j=map(s.factor,(T,t,f,g,l,j))
    C=s.factor(1+l);J=s.factor(1+j);U=s.factor(C*J-1)
    E=s.factor(1+f);D=s.factor(1+g)
    samples={}
    def check(tag,b,u):
        z=s.factor(b/u)
        assert z==1,(tag,z)
        samples[tag]=True
    check('t',t,B*U/(a0*C*j))
    check('s',s0,f*T);check('a',a0,B*U/(j*C*t))
    check('r',r,l*X/(A*v));check('y',y,g*a0*T/A)
    check('v',v,j*X/(B+j*X))
    check('v_ray',v,(U+j*C*t)/(U+C*J*t))
    check('R',R,f*g*t*U/(E*D*C*J))
    check('1+c v',1+c*v,D*C/(C+g))
    check('1-e0 v',ds[0]/alpha[0],E*C/(C+f))
    check('1-e1 v',ds[1]/alpha[1],t*C*J/(U+C*J*t))
    check('old_jacobian',s.Matrix([l,j]).jacobian([r,v]).det(),A*j*(B+j*X)/(X*B))
    # The inverse Jacobian in (s,l,j) uses |da/dt|=a/t and ds/df=T.
    jac=a0**2*T**2*X*B/(A**2*t*j*(B+j*X))
    ray=g*D*C*t*(E*T*U-l*t)/(f*U**3*(C+g)*(C+f+g)**4*T**4*(E+f*t)**3)
    check('full_weight',W*jac,ray)
    return samples
def second_G():
    ref=json.loads((results/'v20edgeG.json').read_text())
    out={}
    for m in modes:
        V=candidate(m)
        order=next(c[4]for c in V if c[4][0]!=V[0][4][0]and c[4][-1]!=V[0][4][-1])
        z=G(m,order);assert not s.expand(z-s.sympify(ref['pieces'][m]['value']))
        out[m]=dict(second_order=order,exact=True)
    return out
def quadrature(n,power=3):
    # Distinct compact variables p=s/A, m=as/(AB), z=Ar/K, w=Ay/P, b=p/(p+m).
    import numpy as np
    from scipy.special import spence
    x,wei=np.polynomial.legendre.leggauss(n)
    x=(x+1)*0.5
    den=x**power+(1-x)**power
    w0=0.5*wei*power*(x*(1-x))**(power-1)/den**2
    x=x**power/den
    b,z,w,v=np.meshgrid(x,x,x,x,indexing='ij',sparse=True)
    wb,wz,ww,wv=np.meshgrid(w0,w0,w0,w0,indexing='ij',sparse=True)
    C=1-z+z*w*v
    h=1-v
    J=b+(1-b)*h;Y=b+(1-b)*z*h
    # Loop over m so only four axes are held at a time.
    out=np.zeros(3)
    Bt=wb*wz*ww*wv*w*(1-w)*(1-z)*C/v*(1-b)**3
    for m,wm in zip(x,w0):
        D=1-m*(z+(1-z)*w)
        W=wm*(1-m)**5*Bt/(m*D**4*(1-b+m*b)**3)
        R=m*w*v*Y**2/(C*(1-m*z*h)*(1-b)*J)
        L=3*np.log(C/(1-z))+np.log((1-m*z*h)/(1-m*z))+np.log(J)
        H=2*R-3*(1+R)*np.log1p(R)+3*spence(1+R)
        out+=[np.sum(W*R),np.sum(W*R*(2*np.log(v)-L)),np.sum(W*H)]
    exact=np.array([float(-s.Rational(31,216)+5*s.pi**2/324),float(valueG()),float(valueH())])
    return dict(nodes=n,power=power,values=out.tolist(),abs_difference=np.abs(out-exact).tolist())
def run():
    fields=identities();print('map',len(fields),'identities',flush=True)
    g=second_G();print('G',len(g),'independent orders',flush=True)
    quad=[]
    for n in (14,22,32,40):
        r=quadrature(n);print(r,flush=True);quad.append(r)
    info=dict(symbolic_map=fields,G_orders=g,quadrature_basis=['R','R*(2log(v)-L_v)','h1(R)'],
              direct_quadrature=quad)
    (results/'v20edgeGH_check.json').write_text(json.dumps(info,indent=1)+'\n',encoding='utf8')
    assert max(quad[-1]['abs_difference'])<1e-7
    return info
if __name__=='__main__':run()

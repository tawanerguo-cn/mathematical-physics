"""Check the B5 nested subtraction as a whole at each phase point."""
from v8b_az import *
from v6ab_build import functions
import sympy as sy
import re

def symbolic():
    body=functions('core/ants.f','A40tilde')
    lines=[]
    for line in body.splitlines():
        if line[:1] in ('c','C','*') or not line.strip():continue
        if line[5:6]=='+':lines[-1]+=line[6:72]
        else:lines.append(line[6:72])
    a,b,x=sy.symbols('a b x')
    c=1-a-b
    edges=sy.symbols('s12 s13 s14 s23 s24 s34')
    d={str(t):t for t in edges}
    for line in lines:
        if '=' not in line:continue
        name,expr=line.replace(' ','').replace('2d0','2').replace('0d0','0').split('=')
        if name in ('s134','s234','wt','A40tilde'):d[name]=eval(expr,{'__builtins__':{}},d)
    t=d['A40tilde']
    s12,s13,s14,s23,s24,s34=edges
    for tr in [{s13:s14,s14:s13,s23:s24,s24:s23},{s13:s23,s23:s13,s14:s24,s24:s14}]:
        assert sy.cancel(t-t.xreplace(tr))==0
    val=sy.cancel(t*s13).subs(dict(zip(edges,[x*a,0,x*b,(1-x)*a,c,(1-x)*b])))
    ant=(b/c+c/b+2*a/(b*c))
    residual=sy.cancel(val-(1+x*x)/(1-x)*ant)
    print(residual)
    assert residual==0
    return str(residual)
def A(i,g,k):
    a,b,c=bilinear(i,k),bilinear(i,g),bilinear(g,k)
    return (b/c+c/b+2*a*(a+b+c)/(b*c))/(a+b+c)
def W(p):
    s=np.array([[bilinear(i,j) for j in p] for i in p]);x=s.sum(1)
    return np.sum(s*(1-s/np.outer(x,x)))/2
def combine(i,g,k):
    a,b,c=DAK(bilinear(i,g),bilinear(g,k),bilinear(i,k))
    m=a*i+b*g+c*k
    return m,i+g+k-m
def checks():
    from v6ab_probe import inspect
    lib=ct.CDLL(str(ROOT/'build/v6ab/k5_10.so'))
    lib.a40tilde_.restype=ct.c_longdouble
    data=[]
    for t,X,ang,lo,hi in cases[:4]:
        tri,(G,L),h,rays,S=example(t,X,ang)
        i,j,k=tri
        I,K=combine(i,j,k)
        m,n=combine(I,G,K);u,v=combine(I,L,K)
        f=A(I,G,K)*A(m,L,n)*W([m,n,L])
        g=A(I,L,K)*A(u,G,v)*W([u,v,G])
        p=[I,K,G,L]
        edges=[bilinear(p[a],p[b]) for a in range(4) for b in range(a+1,4)]
        h4=lib.a40tilde_(*[ct.byref(ct.c_longdouble(z)) for z in edges])*W(p)
        fixed=A(i,j,k)*(f+g-h4)/48
        arc,arcs=azimuth(tri,(G,L),h,rays,lo,hi)
        val=fixed*sum(q-p for p,q in arcs)/(2*pi)+f*arc/(8*S*X*X)
        def direct(phi):
            i,j,k=rotate(tri,phi)
            ev=np.array([i,k,j,L,G])
            # Boost to centre of mass before calling the original weight callback
            Q=ev.sum(0)
            dot=ev[:,:3]@Q[:3]
            ev[:,:3]+=(dot/(Q[3]+1)-ev[:,3])[:,None]*Q[:3]
            ev[:,3]=ev[:,3]*Q[3]-dot
            _,_,terms,_=inspect(5,10,p=ev)
            return float(terms[0,1,[7,18,26,30]].sum())
        from scipy.integrate import quad
        raw=sum(quad(direct,p,q,epsabs=1.e-9,epsrel=1.e-10)[0] for p,q in arcs)/(2*pi)
        err=abs(val-raw)/(1+abs(raw))
        print('group',val,raw,err)
        data.append(dict(t=t,X=X,ang=ang,lo=lo,hi=hi,formula=val,raw=raw,scaled_error=err))
        assert err<1.e-8
    return data
if __name__=='__main__':
    out=dict(symmetry=True,collinear_residual=symbolic(),group=checks())
    (ROOT/'results/v8b_group.json').write_text(json.dumps(out,indent=1)+'\n')

"""Symbolic D-dimensional traces for bare quark-bubble RV."""
from functools import lru_cache
import sympy as s

a,b,c,d,e,f=s.symbols("a b c d e f")
eps=s.Symbol("eps")
h=1-eps
D=2+2*h
A,B,S,u,X,Y=s.symbols("A B S u X Y")
Sij={(1,2):a,(1,3):b,(1,4):c,(2,3):d,(2,4):e,(3,4):f}
def dot(i,j):
    return sum(Sij[tuple(sorted((t,r)))] for t in ({1,2,3,4}-{-i} if i<0 else {i})
               for r in ({1,2,3,4}-{-j} if j<0 else {j}) if t!=r)/s.Integer(2)

@lru_cache(None)
def tr(w):
    if not w:return s.Integer(4)
    if any(x>4 for x in w):
        n=min(i for i,x in enumerate(w) if x>4)
        left=w[n+1:]+w[:n]
        j=left.index(w[n]);mid=left[:j];rem=left[j+1:]
        return (-1)**j*D*tr(mid+rem)+2*sum((-1)**(j-k-1)*tr((x,)+mid[:k]+mid[k+1:]+rem) for k,x in enumerate(mid))
    return sum((-1)**(i-1)*dot(w[0],w[i])*tr(w[1:i]+w[i+1:]) for i in range(1,len(w)))

def currents(j,k):
    return ((k,-j,5),(5,-1,k))
def trace(direct,i,j):
    L,R=currents(2,6)[i],currents(2 if direct else 4,7)[j][::-1]
    if direct:
        # tr(P3 gamma6 P4 gamma7) = 4*(p3_6 p4_7 + p4_6 p3_7 - f/2 g67)
        w=(1,)+L+(2,)+R
        def t(x,y):return tr(tuple({6:x,7:y}.get(z,z) for z in w))
        val=4*(t(3,4)+t(4,3)-f*t(6,6)/2)
    else:
        val=tr((1,)+L+(2,7,3,6,4)+R)
    return (-1)**(i+j+1)*val/16
def direct():
    tmp={a:S,b:(B-u+X)/2,c:(B-u-X)/2,d:(A-u+Y)/2,e:(A-u-Y)/2,f:u}
    val=sum(trace(True,i,j)/([B,A][i]*[B,A][j]) for i in range(2) for j in range(2))
    Z=s.cancel(val.subs(tmp)/u)
    return s.cancel(Z.subs(S,1-A-B+u))
def exchange():
    out=[]
    for i in range(2):
        for j in range(2):
            v=s.cancel(2*trace(False,i,j))
            out.append(s.factor(v))
    return out
def expanded():
    T,U,V=a+b+d,b+c+f,d+e+f
    val=sum(c*v for c,v in zip(exchange(),[V**2,T*V,U*V,T*U]))
    return [s.expand(val).coeff(eps,j) for j in range(2)]

def cse_code(name,params,expr):
    from sympy.printing.cxx import CXX17CodePrinter
    class Code(CXX17CodePrinter):
        def _print_Pow(self,x):
            if x.exp.is_Integer and x.exp>0:
                return '('+'*'.join(['('+self._print(x.base)+')']*int(x.exp))+')'
            raise ValueError(x)
    fmt=Code().doprint
    body=[f'inline R {name}('+','.join('R '+str(t) for t in params)+'){']
    repl,[v]=s.cse([expr])
    body.extend(f'    R {key}={fmt(t)};' for key,t in repl)
    body.extend([f'    return {fmt(v)};', '}'])
    return '\n'.join(body)+'\n'

def code():
    # Perform exact division for the Y=0 angular pole at detector 24.
    from pathlib import Path
    g,m,r,p,Q=s.symbols("g m r p Q")
    T,U,V=a+b+d,b+c+f,d+e+f
    c0,c1,c2,c3=exchange()
    P=(c0*V**2+c1*T*V+c2*U*V+c3*T*U)
    p1=sum(s.expand(c).coeff(eps,1)*v for c,v in zip((c0,c1,c2,c3),(V**2,T*V,U*V,T*U)))
    ss=(a,b,c,d,e,f)
    val='// Derived by src/v4f_trace.py\n'+cse_code('x_trace',ss,p1)
    for i in range(2):
        y=s.Poly(s.expand(P).coeff(eps,i).subs(dict(zip(ss,(B-Q,m,p,Q,g,r)))),Q)
        n0=s.cancel(y.nth(0)/(B*r-g*m))
        assert s.denom(n0)==1 and y.degree()<=4
        val+=cse_code(f'k{i}',(B,m,p,g,r),n0)
        val+=cse_code(f'reg{i}',(B,m,p,g,r,Q),sum(y.nth(j)*Q**(j-1) for j in range(1,y.degree()+1)))
    return val
if __name__=='__main__':
    from pathlib import Path
    (Path(__file__).parent/'v4f_poly.hpp').write_text(code())

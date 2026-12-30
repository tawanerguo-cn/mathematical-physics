"""CF^2 f. Four-quark H, with all Gram divisions removed.
Coefficients from the archived GPLv3 EERAD3 ub12. The scalar representation
uses Feynman-parameter moments rather than EERAD3 recursion in determinants.
"""
from poly_rr3 import *
from amplitude_antenna import read_member
import re,hashlib,ast
from collections import defaultdict
import numpy as np

@lru_cache(None)
def blocks():
    src=read_member('src/Zqq/virtZQ.f')
    assert hashlib.sha256(src).hexdigest()=='8588bb0bab37633e4ef760766fe07591358db8b9c8bc818fff9884693efa0432'
    code=src.decode().split('      function ub12(')[1].split('\n      end')[0]
    names=('s12','s13','s14','s23','s24','s34')
    val=dict(zip(names,ctx(4).gens()))
    lines=[]
    for s in code.splitlines():
        if len(s)<7 or s[0]!=' ':continue
        if s[5]==' ':lines.append(s[6:])
        else:lines[-1]+=s[6:]
    ans=[]
    for line in lines:
        s=line.lower().replace(' ','')
        if not s.startswith('ub12=ub12+'):continue
        st=s.split('ub12=ub12+')[1]
        m=re.match(r'(?:(l[a-z0-9]+\(.+?\))\*)?((?:s[0-9]+\*\*\(-[12]\)\*)+)\((.+)\)$',st)
        if not m:raise ValueError(s[:120])
        label=m[1] or 'one'
        den=dict(re.findall(r's([0-9]+)\*\*\(-([12])\)',m[2]))
        assert den['34']=='2'
        assert set(den)<=set(['34','134','234'])
        i,j=[int(den.get(k,0)) for k in ['134','234']]
        tree=ast.parse(m[3],mode='eval')
        for node in ast.walk(tree):
            assert isinstance(node,(ast.Expression,ast.Constant,ast.BinOp,ast.UnaryOp,ast.Pow,ast.Add,ast.Sub,ast.Mult,ast.USub,ast.UAdd,ast.Name,ast.Load)),node
        poly=eval(compile(tree,'ub','eval'),{'__builtins__':{}},val)
        ans.append((label,i,j,poly))
    assert len(ans)==34,len(ans)
    return ans

def looppack(S,U,A,B,triangle,box,l12,log,rec):
    # triangle[n]: C0, C_z, C_x, C_xz, C_z2, C_x2
    c,z,x,xz,zz,xx=triangle
    out={'one':1,'log(s12**(-1)*s1234)':-log(S),'log(s34**(-1)*s1234)':-log(U),
         'log(s134**(-1)*s1234)':-log(A),'log(s234**(-1)*s1234)':-log(B),
         'lc0(p12,p34)':c,'lc1(p12,p34)':z,'lc1(p34,p12)':x,
         'lc2(p12,p34)':xz,'lc3(p12,p34)':zz,'lc3(p34,p12)':xx}
    for i,j,a,b in [('1','2',A,B),('2','1',B,A)]:
        for v,edge in [(l12(U,a),'p34'),(l12(b,1),'p'+j+'34')]:
            for k,w in enumerate(v):out['lc%d(p%s,%s)'%(k+1,i,edge)]=w
        d0,dx,dy,dz,dw=box(S,U,b)
        # d0=+int 1/T. Eliminate Ld0 using the D=6 identity.
        D={'0':(a*b-U)*rec(b)*d0-((a+b)*F(1,2)-U*rec(b))*c if isinstance(a,type(S)) and hasattr(a,'to_dict') else
                    (a*b-U)*rec(b)*d0-((a+b)/2-U*rec(b))*c,
           '1':d0-c,'21':2*dw-z,'22':2*dz-(c-z-x),'24':2*dx-x}
        for k,w in D.items():out['ld%s(p%s,p%s,p34)'%(k,i,j)]=w
    return out
def polysH(N,K,R,h=6):
    # R parameterizes all loop Feynman polynomials, K the A,B propagators
    S,V,W,Y,Z,U=ctx(4).gens()
    A=V+W+U;B=Y+Z+U
    def rec(t):return gfun(t,K)
    def log(t):return -sum(F(1,j)*(1-t)**j for j in range(1,R+1))
    tri=kernel_poly(S,U,None,R)
    def box(s,u,b):return kernel_poly(s,u,b,R)
    def l12(a,b):
        return [sum((1-a)**(k-j)*(1-b)**j*comb(k,j)*beta(j+n+1,k-j+1)
             for k in range(R) for j in range(k+1)) for n in [0,1]]
    basis=looppack(S,U,A,B,tri,box,l12,log,rec)
    r,s=rec(A),rec(B)
    poly=ctx(4).constant(0)
    for label,i,j,p in blocks():
        poly+=p*basis[label]*r**i*s**j
    pr=poly.compose(S,Y,Z,V,W,U)
    B0=ctx(4).constant(0)
    for inds,p in terms(4)[0].items():B0+=p*r**inds.count(3)*s**inds.count(6)
    # Truncated loop kernels do not preserve the daughter exchange identity.
    even=(poly+pr+(poly+pr).compose(S,W,V,Z,Y,U))/2
    return (even/16+(16+3*(log(U)-log(S)))*B0)*U**(h-2)*gfun(U,N)**h

def kernel_poly(s,u,b,R):
    # Dirichlet integral of eta sum(1-eta F)^k. eta=3 for both kernels.
    n=3 if b is None else 4
    outs=([(),(2,),(0,),(0,2),(2,2),(0,0)] if n==3 else [()]+[(j,) for j in range(4)])
    ret=[ctx(4).constant(0) for _ in outs]
    for h in range(R):
        c=3*(-3)**h*comb(R,h+1)*factorial(h)
        for i in range(h+1):
            for j in range(h+1-i):
                for k in (range(h+1-i-j) if n==4 else [0]):
                    l=h-i-j-k
                    nu=[i+l,i+j,j+l] if n==3 else [i+l,k,i+j,k+j+l]
                    A=F(c,factorial(i)*factorial(j)*factorial(k)*factorial(l))
                    v=s**i*u**j*(b**k if n==4 else 1)*A
                    for w,idx in enumerate(outs):
                        d=1
                        for p,x in enumerate(nu):d*=factorial(x+idx.count(p))
                        ret[w]+=v*F(d,factorial(2*h+n-1+len(idx)))
    return ret
if __name__=='__main__':
    mp.dps=48
    print(len(blocks()))
    N,K,R=map(int,sys.argv[1:])
    t=time.time()
    P=polysH(N,K,R)
    print(N,K,R,len(P),time.time()-t,flush=True)
    q=weights(4,P)
    y={k:mp.nstr(evaluate(read(v),'.5'),25) for k,v in q.items()}
    print(y,time.time()-t)
    (ROOT/('results/v3_%d_%d_%d.json'%(N,K,R))).write_text(json.dumps(dict(N=N,K=K,R=R,H=q,half=y))+'\n')

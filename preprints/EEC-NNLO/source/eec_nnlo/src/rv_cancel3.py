"""Remove apparent inverse A,B and prove the transverse Ward double zero at tau=0."""
from poly_v3 import *
import sympy as sp

def check():
    a,b,t,x,y,z=ctx(4).gens()
    u=a*b*t;s=1+u-a-b
    rows=[];C={}
    for lab,i,j,v in blocks():
        p=v.compose(s,a*x,a-u-a*x,b*y,b-u-b*y,u)
        if lab in ('log(s12**(-1)*s1234)','log(s34**(-1)*s1234)','lc0(p12,p34)','lc1(p12,p34)','lc1(p34,p12)'):
            assert (i,j)==(1,0)
            C[lab]=p
            continue
        if lab in ('lc1(p1,p34)','lc2(p1,p34)'):i+=1
        if lab in ('lc1(p2,p34)','lc2(p2,p34)'):j+=1
        assert not divmod(p,a**i*b**j)[1]
        rows.append([lab,i,j])
    ls,lu,c,cz,cx=C.values()
    for p in (c+u*ls+s*lu,cz-2*u*ls+(1-u-s)*lu,cx+(1-s-u)*ls-2*s*lu):
        assert not divmod(p,a)[1]
    return rows

def leading():
    a,b,x,y,la,lb,ls,lu,c,ja,jb=sp.symbols('a b x y La Lb Ls Lu C Ja Jb')
    d=a+b;s=1-d
    cx=-ls/d
    cz=(-lu-s*(c-2*cx))/d
    xz=(1-s*cx)/(2*d)
    zz=-(3*s*d*cz+s*s*c+lu-2*s)/(2*d*d)
    tri=[c,cz,cx,xz,zz,cx/2]
    log={s:ls,a:la,b:lb,0:lu}
    def box(s,u,h):
        j={a:ja,b:jb}[h]; l=log[h]
        jh=(-s*ls/d-l-s*j)/(d-h)
        jt=(-h*l/(1-h)-ls-h*j)/(d-h)
        return j,jt/2,(j-jt)/2,(j-jh)/2,jh/2
    def l12(r,h):
        return [(log[h]-log[r])/(h-r),1/h] if r==0 else [-log[r]/(1-r),(1+r*log[r]/(1-r))/(1-r)]
    sym=sp.symbols('s12 s13 s14 s23 s24 s34')
    def calc(a,b,x,y):
        basis=looppack(s,sp.Integer(0),a,b,tri,box,l12,log.get,lambda t:1/t)
        v=dict(zip(sym,[s,a*x,a*(1-x),b*y,b*(1-y),0]))
        return sum(sp.sympify(str(p)).subs(v,simultaneous=True)*basis[k]/(a**i*b**j) for k,i,j,p in blocks())
    w=calc(a,b,x,y)+calc(b,a,y,x)
    Q=sp.Poly(sp.cancel(sp.together(w)),x,y)
    return Q
if __name__=='__main__':
    parts=check()
    print('power check after triangle identities passed',len(parts))
    p=leading()
    print(p.total_degree(),flush=True)
    q,r=sp.div(p,sp.Poly((p.gens[0]-p.gens[1])**2,*p.gens))
    print('remainder',str(r)[:850],flush=True)
    assert r.is_zero and q.total_degree()==0
    h=sp.factor(q.as_expr())
    print(str(h)[:580])
    (ROOT/'results/rv_cancel3.json').write_text(json.dumps(dict(bounds=parts,leading_factor="(x-y)^2",coefficient=str(h)),indent=2)+'\n')

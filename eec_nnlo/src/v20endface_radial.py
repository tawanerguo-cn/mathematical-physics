"""Independent k=0 GS projection. Fix s_qK as scale and integrate the free gluon first."""
import sympy as s
from v20endface_psbuild import coeffs
from v20endface_pp_check import left,point,integer,C,ctx
from v20endface_primary import e,H,ROOT
from endpoints import _read
import json

def table():
    out=[]
    for (A,B,c,k,j,l,i,q,m,r),s0 in coeffs().items():
        if k or B==0:continue
        assert A==B==-1 and l==0 and c==-1-j
        R=1+j+r
        a,b=3+m+c-4*e,i-3*e
        Y,Z=q+2-2*e,2+i+m-6*e
        d=2*e+j
        G,J=H+c,H+R
        n=[H-1,H+3*e,1-3*e-H,H+d,G,J-d,J+G,Y,Z]
        den=[-3*e,2*H+3*e-1,H,2*H+R,G+J-d,Y+Z]
        def t(v):return integer(v),int(s.expand(v).coeff(e))
        out.append(([t(u) for u in (a,b,-d,G,G+J-d)],list(map(int,s.Poly(2*s0,e).all_coeffs())),
                    [t(u) for u in n],[t(u) for u in den]))
    return out

def at(tab,z,N):
    def arg(t):return t[0]+z*t[1]
    out=C(0)
    for key,p,n,d in tab:
        v=C(0)
        for c in p:v=z*v+c
        for t in n:v*=arg(t).gamma()
        for t in d:v/=arg(t).gamma()
        a,b,*A=map(arg,key)
        B=(C(0),C(0),C('1.28'))
        out+=v*(left(a,b,A,B,N)+left(b,a,B,A,N))
    return out*(-z*3*C(1).digamma()).exp()/(1-z)

def run():
    ctx.prec=210
    tab=table()
    exact=_read(json.loads((ROOT/'results/v20endface_psexact.json').read_text(encoding='utf-8'))['GS']['k_zero'])
    obj={}
    for n,r,N in [(10,'0.004',90),(18,'0.002',140)]:
        sums=[C(0) for i in range(5)]
        for j in range(n//2+1):
            z=C(r)*(C(0,2*j)*C.pi()/n).exp()
            v=at(tab,z,N)
            assert v.is_finite()
            for i in range(5):sums[i]+=(v*z**(3-i)).real*(1 if j in (0,n//2) else 2)/n
        vals=[g.real.mid()for g in sums]
        err=max(abs(float(t-C(str(exact.coeff(e,j).evalf(50))).real)) for j,t in enumerate(vals,-3))
        obj[str(n)]=dict(N=N,r=r,values=[x.str(32)for x in vals],maxdiff=err)
        print(n,obj[str(n)],flush=True)
    assert err<1.e-12
    (ROOT/'results/v20endface_radial.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()

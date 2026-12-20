"""Independent Euler averages of the two unexpanded Gauss functions."""
import json
from functools import lru_cache
import sympy as s
from flint import ctx,acb as C,acb_poly as Poly
from v20endface_pp import rows,e,ROOT,integer
from endpoints import _read

def series(a,b,c,N):
    t=[C(1)]
    for j in range(N-1):t.append(t[-1]*(a+j)*(b+j)/((c+j)*(j+1)*2))
    return Poly(t)

def left(x,y,A,B,N):
    u,v,w=B
    d=w-u-v
    pre=series(*A,N)*series(1-y,1,1,N)
    def integral(a,b,c,z):
        p=pre*series(a,b,c,N)
        return sum(p[j]/(z+j)for j in range(N))/2**z
    return w.gamma()*(d.gamma()*(w-u).rgamma()*(w-v).rgamma()*integral(u,v,1-d,x)
        +(-d).gamma()*u.rgamma()*v.rgamma()*integral(w-u,w-v,1+d,x+d))

def compiled(scheme):
    def a(v):
        E=s.expand(v)
        return (integer(E),int(E.coeff(e)))
    def d(v):
        return tuple(int(x) for x in s.Poly(v,e).all_coeffs())
    table=[]
    for (P,Q,L,R,T,D,A,B,Z),(c,num,den) in rows(scheme):
        n,m=s.fraction(s.cancel(c))
        table.append(([a(g) for g in (Q,L,-A,-B,2-2*e+Z,D,R,R+T)],
                      d(n),d(m),tuple(a(u) for u in num+[R,T]),tuple(a(u) for u in den+[R+T])))
    return table

def at(table,z,N):
    def arg(v):return v[0]+z*v[1]
    def poly(v):
        g=C(0)
        for i in v:g=g*z+i
        return g
    @lru_cache(None)
    def gam(v):return arg(v).gamma()
    out=C(0)
    for vec,p,q,num,den in table:
        v=poly(p)/poly(q)
        for k in num:v*=gam(k)
        for k in den:v/=gam(k)
        x,y,*r=map(arg,vec)
        out+=v*(left(x,y,r[:3],r[3:],N)+left(y,x,r[3:],r[:3],N))
    return out*(-z*3*C(1).digamma()).exp()

def point(table,n,r,N):
    sums=[C(0) for k in range(5)]
    for j in range(n//2+1):
        z=C(r)*(C(0,2*j)*C.pi()/n).exp()
        val=at(table,z,N)
        assert val.is_finite()
        for k in range(5):sums[k]+=(val*z**(3-k)).real*(1 if j in (0,n//2) else 2)/n
    return [t.real.mid() for t in sums]

def run():
    data=json.loads((ROOT/'results/v20endface_pp.json').read_text(encoding='utf-8'))
    ctx.prec=190
    out={}
    for mode in ('PP','SS'):
        t=compiled(mode)
        v=_read(data[mode]['value'])
        out[mode]=[]
        for n,r,N in [(10,'0.004',86),(14,'0.002',142)]:
            row=point(t,n,r,N)
            vals=[float(x) for x in row]
            expected=[float(v.coeff(e,k))for k in range(-3,2)]
            err=max(abs(a-b)/(1+abs(b)) for a,b in zip(vals,expected))
            print(mode,n,vals,expected,err,flush=True)
            out[mode].append(dict(n=n,r=r,N=N,numeric=[x.str(23) for x in row],scaled_difference=err))
        assert err<1e-10
    (ROOT/'results/v20endface_pp_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':run()

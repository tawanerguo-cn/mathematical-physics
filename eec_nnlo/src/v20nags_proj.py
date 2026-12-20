"""Secondary spin projection at fixed total secondary energy E, gluon energy y
and invariant ratio k=t/y. Stored polynomials use E, k, s, y in that order.
"""
from v20nags import *
E,k,s,y=map(F,C.gens())
t=k*y
X=E-2*s-t
Y=y-t
D=1-E+s-Y
z0=E-2*s/k
lam2=E**2-4*s
xi=E*k-k**2-s
basefile=folder/'base.json.gz'
def transform():
    args=(X.n,Y.n,s.n,t.n)
    def sub(v):
        return F(v.n.compose(*args),v.d.compose(*args))
    return {name:sub(v) for name,v in load().items()}

def spin(raw,key):
    # Substitute H=Z-G, then reduce modulo G^2−t^2, absorbing the quotient.
    a={};b={}
    from math import comb
    for (j,h,g,n),f in raw.items():
        if n!=key:continue
        for i in range(h+1):
            p=h-i; r=g+i
            v=f*((-1)**i*comb(h,i))
            if j:
                b[p,r%2]=b.get((p,r%2),F())+v*t**(r//2*2)
                for j2 in range(r//2):
                    u=p,r-2-2*j2
                    a[u]=a.get(u,F())-v*t**(2*j2)
            else:
                a[p,r]=a.get((p,r),F())+v
    a0,azz,azg,agg=[a.get(f,F())for f in [(0,0),(2,0),(1,1),(0,2)]]
    b0,bzz,bzg,bzzzg=[b.get(f,F())for f in [(0,0),(2,0),(1,1),(3,1)]]
    assert not (b0+bzz*z0**2+t*z0*(bzg+bzzzg*z0**2)).n
    return (a0,azz,azg*t,agg*t**2,b0/t**2,bzz/t**2,bzg/t,bzzzg/t)
def make():
    start=time.time()
    r=transform()
    out={}
    for key in sorted(set(k for b,h,g,k in r)):
        for i,v in enumerate(spin(r,key)):
            out[key,i]=v
            print(key,i,len(v.n),len(v.d),v.d.factor(),round(time.time()-start,2),flush=True)
    save(basefile,out)
def basis():
    values=load(basefile)
    return {key:[values[key,i]for i in range(8)]for key in sorted(set(k for k,i in values))}
if __name__=='__main__':make()

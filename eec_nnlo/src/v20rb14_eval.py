"""Numerical projection of the exact Appell polynomial table."""
from v20rb14_exact import *
from v20rb9_run import run
from v20master_rr import evaluate,collect

def encode(tab):
    info,W=tab
    out=[]
    for (i,c,a,s),row in W.items():
        for j,poly in enumerate(row):
            if not poly:continue
            u=defaultdict(dict)
            for (p,l),v in poly.terms():u[int(l)][int(p)]=v
            for l,coef in u.items():
                out.append((i,c,a,s,j,l,AP([coef.get(k,0)for k in range(max(coef)+1)])))
    return info,out

def compile_exact(T):
    return encode(exact(T,True))

def numerical(h,table,N):
    (lo,f0,ts,p1,s1,d1,den,off,lbase),D=table
    k0,p0,n0,a0,b0,d0=lo
    ell0=a0+b0
    smax,tmax=f0[-2:]
    a=face_seed(h,lo)/(4*h+2+k0+p0)
    b0w=mult(h,a0)*mult(h,b0)/mult(2*h,ell0)
    k=b0w/mult(2*h+ell0,smax-ell0)/mult(4*h+2+ts,tmax-ts)
    pk=mult(2*h+1,k0)/(den*mult(2*h+1+p0,p1-p0)*mult(2*h+ell0,s1-ell0)*mult(3*h+d0,d1-d0))
    fac=[a*pk]*3+[pk]*3+[k*pk]*3
    F=plus(fundamental(h,lo,N),master(h,f0,N))
    G=defaultdict(dict)
    for i,c,al,s,j,l,v in D:
        G[l+lbase,0,al,s,0][(i,c),j]=fac[j]*v(h)
    return F,G,off

def transfer(h,tab,N,angles=('0.5',),shift=None):
    ctx.prec=max(625,ctx.prec)
    h=h.mid()
    F,G,x=numerical(h,tab,N)
    return outer_fast(F,G,x,h,N,angles,shift or '1e-23',reg='1e-18' if N<190 else '1e-21')

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(138,)
    T=data(ids)
    st=time.monotonic()
    tab=compile_exact(T)
    ctx.prec=625
    h=C('1.043')
    print('compile',len(tab[1]),time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),h-1,140)
    for N,shift in [(164,'1e-12'),(212,'1e-16')]:
        V=transfer(h,tab,N,('0.5','M1'),shift)
        for k,r in V.items():print(k,r['0.5'].str(16),(r['M1']/ref[k][1]-1).str(9))
        print(time.monotonic()-st,flush=True)

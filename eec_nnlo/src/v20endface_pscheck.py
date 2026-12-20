"""Check final d transport by regularized Frobenius and adjoint series.
No alternating Euler sums and no endpoint connection matrices in this step.
"""
import numpy as np
from math import factorial
from v20endface_psexact import *
from moments_v0 import at_one
from endpoints import _read
N=6
def vector():
    return np.zeros((N,64))
def sh(a):
    return np.concatenate((np.zeros_like(a[:1]),a[:-1]),axis=0)
def times(a,b):
    vals=np.sum(a*b[::-1],axis=-1)
    return np.array([sum(np.dot(a[i],b[j-i]) for i in range(j+1))for j in range(N)])
def exp(a):
    return np.array([a**i/factorial(i)for i in range(N)])
def convs(f,v):
    return np.array([sum(f[i]*v[j-i] for i in range(j+1))for j in range(N)])
def mat(M):
    A=np.zeros((64,64))
    for i,row in enumerate(M):
        for j,c in row:A[i,j]=float(c)
    return A

def numeric(g,cap,radial):
    W=systems(g)[2]
    inv,proj=map(mat,inverse(W[0]))
    A0,A1,Am=[np.array(t.tolist(),dtype=float)for t in W]
    a0,a1,am,da=[vector() for k in range(4)]
    data=json.loads((ROOT/'results/v20endface_psreduce.json').read_text(encoding='utf-8'))
    for goal,s0,j,v in data:
        if g!=goal or radial!=s0:continue
        b,j=divmod(j,128)
        slope,i=divmod(j,64)
        if (slope or s0) and (b or (slope and s0)):continue
        target=da if (slope or s0) else (a0,a1,am)[b]
        for n,value in enumerate(v):
            if Q(value):target[n-2,i]+=float(Q(value))
    # Primitive B in the lower half. B' + e B W = e a. Keep the
    # residue of B in the temporary endpoint regulator explicitly.
    t=a0@proj
    u=a0@inv+da@proj
    ht=t.copy();hu=u.copy()
    ts=t.copy();ta=t.copy()
    us=u.copy();ua=u.copy()
    for m in range(1,cap):
        v=sh(ts@A1-ta@Am)
        w=sh(us@A1-ua@Am-a1+(-1)**(m-1)*am)
        for l in range(N):
            t[l]=(v[l]-(t[l-1]@A0 if l else 0))/m
            u[l]=(w[l]-(u[l-1]@A0+t[l-1] if l else 0))/m
        ht+=t*2.**(-m)
        hu+=u*2.**(-m)
        ts+=t;ta=t-ta
        us+=u;ua=u-ua
    total=np.zeros(N)
    pole=np.zeros(N)
    for rho,U in boundary(g,at_one,N-1).items():
        z=np.asarray([list(t.evalf(17)) for t in U],dtype=float)
        y=z.copy();ys=y.copy();ya=y.copy()/2
        s1=-times(a1,y)/rho
        for m in range(1,cap):
            k=sh(-(ys@A0.T+ya@Am.T))
            for l in range(N):y[l]=(k[l]+(A1@y[l-1]-rho*y[l-1] if l else 0))/m
            b=sh(times(a0,ys)+times(am,ya)-times(a1,y))
            for l in range(N):b[l]=(b[l]-(rho*b[l-1] if l else 0))/m
            s1+=b*2.**(-m)
            z+=y*2.**(-m)
            ys+=y;ya=(ya+y)/2
        f=exp(-rho*np.log(2.))
        total+=convs(f,s1+times(hu,z)-np.log(2.)*sh(times(ht,z)))
        pole+=convs(f,times(ht,z))
    pref=evaluate([(1,[1+2*e,1-4*e],[1-5*e])],N-1)
    p=[float(pref.coeff(e,i)) for i in range(N)]
    return convs(p,total),max(abs(pole))

def run():
    expected=json.loads((ROOT/'results/v20endface_psexact.json').read_text(encoding='utf-8'))
    out={}
    for g,rr in [(False,False),(True,False),(True,True)]:
        name=('GS' if g else 'PS')
        key='k_zero' if rr else 'k_positive'
        v=_read(expected[name][key])
        exact=np.array([float(v.coeff(e,i))for i in range(-4,2)])
        d=[]
        for cap in [26,60,88]:
            vals,res=numeric(g,cap,rr)
            err=max(abs(vals-exact)/(1+abs(exact)))
            print(name,key,cap,err,res,flush=True)
            d.append(dict(N=cap,values=vals.tolist(),residual_pole=res,scaled_error=err))
        print(exact,vals,flush=True)
        assert err<1.e-8 and res<1.e-9
        out[name+'_'+key]=d
    (ROOT/'results/v20endface_pscheck.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':run()

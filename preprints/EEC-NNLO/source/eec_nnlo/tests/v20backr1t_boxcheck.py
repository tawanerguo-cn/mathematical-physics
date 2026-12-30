"""Check three independent finite two-dimensional moments of the box push."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backr1t_boxfinish import *
from scipy.special import spence
import numpy as np,math
def trilog(x):
    y=np.abs(np.log(x))
    # Li_3(-exp(-y)) from its Taylor expansion and an ordinary series.
    a=np.minimum(y,1.0)
    v=-.75*float(sp.zeta(3))+a*np.pi**2/12-a*a*np.log(2)/2+a**3/12
    for k in range(2,32,2):
        v+=float(sp.polylog(1-k,-1))*a**(k+2)/math.factorial(k+2)
    w=np.zeros_like(y)
    s=-np.exp(-np.maximum(y,1.0))
    for k in range(40,0,-1):w=s*(w+1/k**3)
    v=np.where(y<=1,v,w)
    return np.where(x<=1,v,v-(y**3+np.pi**2*y)/6)
def direct(i,n,q=4):
    z,w=np.polynomial.legendre.leggauss(n)
    z=(1+z)/2;H=z**6+(1-z)**6
    W=3*w*z**5*(1-z)**5/H**2
    v=z**6/H;r=(1-z)**6/H
    masses=[v[:,None],r[:,None]*v[None,:],r[:,None]*r[None,:]]
    c=masses.pop(i);a,b=masses
    e=(q-1)*np.log(a*b*c)
    res=[]
    for k in range(4):
        h=0
        for x,d,t in ((a,c/b,1),(b,c/a,1),(1,c/(a*b),-1)):
            f=(1,-np.log1p(d),-spence(1+d),trilog(d))
            h+=t*sum((np.log(x)+e)**j/math.factorial(j)*f[k-j]for j in range(k+1))
        res.append(float(np.sum(h*W[:,None]*W[None,:])))
    return res
def main():
    rows=[]
    for i in range(3):
        a,d=[m for m in masks if m!=masks[i]]
        p=[1+int(i==0),int(i!=0),int(i!=1),int(i!=2),0,0]
        rows.append([a,d,i,p,["1"],[[[0,0,0],"1"],[[0,0,1],"1"]]])
    T=output(prep(rows),4)
    ans={}
    for (c,k,m,w),x in T.items():
        val=mz(5).basis[m]*period(w)*sp.Rational(str(x))
        ans[c,k]=ans.get((c,k),0)+val
    out=[]
    for i in range(3):
        E=[sp.expand(ans.get((i,k),0))for k in range(2,6)]
        D=direct(i,88)
        err=max(abs(float(a)-f)for a,f in zip(E,D))
        print(i,E,D,err,flush=True)
        assert err<1e-7
        out.append([i,list(map(str,E)),D,err])
    (results/'v20backr1t_boxcheck.json').write_text(json.dumps(out,indent=1),encoding='utf8')
if __name__=='__main__':main()

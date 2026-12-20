"""PS soft integral with (s_2g/H4)^delta. The primary leg 1 is measured.
The PS normalization includes all four equivalent assignments of the pair.
"""
from math import comb
import json

import numpy as np
from scipy.special import spence

import v20nasoft as S


def gluon(edge):
    """Closed massless-vector limit for one hard event before any projection."""
    s,m,n,k,l,L = (np.log(h) for h in edge)
    return np.array([-2*(s+L)+m+n+k+l,
                     -s*s+.5*(k+l)**2+.5*s*(m+n-k-l)+.5*(m*k+n*l)-L*(k+l)])


def pair_product(a,r,b,s,H):
    """<P log(f) log(g)>; a,b are mean logs and r,s their two Fourier ratios."""
    v = np.minimum(r*s,1.)
    result = H[0]*(a*b+2*spence(1-v))
    # At v=1, (1-v**n)*log(1-v) has a removable zero. The other
    # terms in G_n are finite, with G_n(1)=HarmonicNumber(n)/n.
    y = np.minimum(v,np.nextafter(1.,0.))
    for n in range(1,len(H)):
        Gn = np.where(v==1.,sum(1/k for k in range(1,n+1))/n,S.tail(y,n))
        f = -(a*s**n+b*r**n)/n + (r**n+s**n)*Gn
        for k in range(1,n):
            f += r**k*s**(n-k)/(k*(n-k))
        result += 2*H[n]*f
    return result


def project(z,q,h,t):
    """Coefficients of log(u)^0..2 for delta^-1 and delta^0."""
    W,A,B,u,poly,fs,weight = S.ps(z,q,h,t,raw=True)
    H = [sum(comb(k,(k-n)//2)*poly[k]/2**k for k in range(n,len(poly),2))
         for n in range(len(poly))]
    # The full logarithms include ln(A_i); ratio signs have not been folded.
    logs, means = [], []
    for atom,(_,_,amp,d,e) in zip((A,B),fs):
        for g,D in [(amp,d),(-amp,e)]:
            p = np.hypot(D,g)+D
            a,r = np.log(atom*p/2), -g/p
            logs.append((a,r))
            means.append(H[0]*a-2*sum(H[j]*r**j/j for j in range(1,len(H))))
    m,n,k,l = means
    s = np.log(W)

    def prod(i,j):
        return pair_product(*logs[i],*logs[j],H)

    c = (-s*s*H[0]+.5*s*(m+n-k-l)
         +.5*(prod(2,2)+prod(3,3)+2*prod(2,3)+prod(0,2)+prod(1,3)))
    zero = np.zeros_like(c)
    return np.array([[m+n+k+l-2*s*H[0],-2*H[0],zero],
                     [c,-k-l,zero]])*weight


def block(z,q,dq,n,degree):
    e = 1-z
    limit = np.minimum(e/q,z/(1-q))
    U = q*(1-q)/(z*e)
    t,dt = S.grid(n,degree)
    face = project(z,q[:,None],0.,t)
    L = np.log(U[:,None]*(limit[:,None]*t)**2)
    out = S.total(S.moments(face,L),.5*dq[:,None]*dt)
    ok, h, j = S.intervals(S.radial_breaks(z,q,limit),n,degree)
    q,dq = S.repeat(q,ok),S.repeat(dq,ok)*j/h
    w,v = np.minimum(q*h/e,np.nextafter(1.,0.)),np.minimum((1-q)*h/z,np.nextafter(1.,0.))
    g = w*v
    A = w+z*(1-w)*(1-v)
    B,C = (1-w)*(e+z*v),(1-v)*(z+e*w)
    lo = e/(e*A+np.sqrt(e*z*B*C))
    hi = h*(-e*(2*q-1)+(2*q-1)**2*h+q*(1-q)*h/z*(1-(2*q-1)*h))
    hi /= g*(z*(B+g)+np.sqrt(e*z*B*C))
    ok,t,j = S.intervals([0.,np.minimum(1,lo),np.clip(hi,0,1),1.],n,degree)
    t = np.minimum(t,np.nextafter(1.,0.))
    q,h,dq,g = (S.repeat(u,ok) for u in (q,h,dq,g))
    diff = project(z,q,h,t)-project(z,q,0.,t)
    out[:,3] += S.total(S.value(diff,np.log(t*t*g)),dq*j)
    return out


def evaluate(z=.5,n=36,degree=4):
    """Rows delta^-1,0 and columns nu^-3,-2,-1,0."""
    if not 0<z<1 or n<2 or degree<1:
        raise ValueError((z,n,degree))
    cuts = sorted(set([0.,1-z,.5,1.]))
    q,dq = S.grid(n,degree)
    batch = max(1,12000//n**2)
    out = np.zeros((2,4),dtype=np.longdouble)
    with np.errstate(divide="raise",invalid="raise"):
        for a,b in zip(cuts,cuts[1:]):
            for i in range(0,n,batch):
                sl = slice(i,i+batch)
                out += block(z,a+(b-a)*q[sl],(b-a)*dq[sl],n,degree)
    return np.asarray(out,float)


def archive():
    data = dict(channel="FAf",counterterm="S_PS",regulator="(s_2g/H4)^delta * (u/H4)^nu",
                order="delta then nu", delta=[-1,0],nu=[-3,-2,-1,0],
                normalization="Born, a=alpha_s/(2*pi), dz, four PS pairs",
                z=.5,samples=[])
    for n,degree in [(36,3),(44,4),(50,4)]:
        data["samples"].append(dict(n=n,degree=degree,PS=evaluate(.5,n,degree).tolist()))
    a,b = [x["PS"] for x in data["samples"][-2:]]
    data["last_absolute_change"] = np.abs(np.subtract(a,b)).tolist()
    data["estimate"] = "last sample, no certified error"
    (S.ROOT/"results/v20nasoft_v.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    return b


if __name__=="__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("z", nargs="?", type=float, default=.5)
    p.add_argument("-n", type=int, default=36)
    p.add_argument("--degree", type=int, default=4)
    p.add_argument("--archive", action="store_true")
    args = p.parse_args()
    print(json.dumps(archive() if args.archive else evaluate(args.z,args.n,args.degree).tolist(),indent=2))

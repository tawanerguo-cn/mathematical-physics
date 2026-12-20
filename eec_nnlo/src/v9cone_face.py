"""Physical polar angular kernel at fixed r,x,y. All six colors, no merged denominators."""
from v9cone_split import parent,mass,Q,T,log,root,json
from flint import fmpq_poly as P
from itertools import combinations
from collections import defaultdict
from functools import cache
from math import prod,comb
import numpy as np
import mpmath as mp
from scipy.special import roots_jacobi
def mpq(q):
    return mp.mpf(int(q.p))/int(q.q)
def faces(x,y,z,r):
    L=z*x*y;A=x-L;B=y-L;m=1-x-y+L;Z=m*L/(A*B);W=1-Z
    assert all(v>0 for v in [A,B,m,*r]) and sum(r)==1
    assert all(t!=Z and 1-t!=Z for t in r)
    s=P([0,1])
    # Momenta are (parent, reference, hard 1, hard 2). Return constant,
    # variation scale squared, slope along cosine, and angular mass scale.
    for i,j in combinations(range(3),2):
        R=r[i]+r[j]
        t=r[i]/R
        u=W*R+Z*(1-R)+s
        d=4*W*Z*R*(1-R)
        yield f'S{i}S{j}',t,[A*R,B*u,m,L,A*(1-R),B*(1-u)],d,m*R
    for k,v in enumerate(r):
        if v>Z:continue
        i,j=[l for l in range(3)if l!=k]
        t=L/(L+A*v)
        u=(W*r[i]+(Z-v)*r[j])/(1-v)**2+s
        d=4*W*(Z-v)*r[i]*r[j]/(1-v)**4
        yield f'D2S{k}',t,[L+A*v,B*u/t,B*(1-u)/t,A*r[i],A*r[j],m*(Z-v)/Z],d,B*Z*(1-v)
def average(rat,d,h):
    # Each term is polynomial plus inverse powers of an affine factor.
    out=defaultdict(Q);pol=P([])
    for N,E in rat:
        R=prod(E,start=P([1]))
        q,v=divmod(N,R);pol+=q
        if not v:continue
        for f,j in R.factor()[1]:
            assert f.degree()==1
            p=f**j
            g,b,_=(R//p).xgcd(p)
            t=(b*v)%p
            for k in range(j,0,-1):
                t,a=divmod(t,f);out[f[0],f[1],k]+=a[0]/g[0]
    val=mp.mpf(0)
    for i in range(0,pol.degree()+1,2):val+=mpq(pol[i]*d**(i//2))*mp.rf(.5,i//2)/mp.rf(mpq(h),i//2)
    for (a,b,k),v in out.items():
        if v:
            assert b*b*d<a*a
            val+=mpq(v/a**k)*mp.hyp2f1(mp.mpf(k)/2,mp.mpf(k+1)/2,mpq(h),mpq(d*b*b/a**2))
    x,w=roots_jacobi(256,float(h)-1.5,float(h)-1.5)
    pts=x*np.sqrt(float(d))
    def ev(q):return np.polynomial.polynomial.polyval(pts,list(map(float,q.coeffs())))
    y=sum(ev(N)/prod(ev(a)for a in E)for N,E in rat)
    ref=w@y/w.sum()
    return val,ref
@cache
def terms():return parent()
def run(sample,h=Q(1)):
    mp.mp.dps=65
    out={}
    colors=['FFF','FFA','FAA','FFf','FAf','S']
    total=defaultdict(lambda:mp.mpf(0));worst=0.
    for name,t,S,d,scale in faces(*sample):
        S=list(map(Pwrap,S))
        assert sum(S)==P([1])
        assert all(s[0]>0 and s[0]**2>d*s[1]**2 for s in S)
        args=[P([t]),*S,P([1-h]),P([]),P([]),P([])]
        def calc(P0):
            a=P([])
            for m,w in P0.terms():
                a+=w*prod(q**int(i)for q,i in zip(args,m)if i)
            return a
        mm={i:calc(mass(i))for i in {m for dd in terms().values()for E in dd for m in E}}
        result={}
        for col,rows in terms().items():
            pairs=[(calc(p),[mm[i]for i in F])for F,p in rows.items()]
            pairs=[(n,f)for n,f in pairs if n]
            value,ref=average(pairs,d,h)
            err=abs(float(value)-ref)/(1+abs(float(value)))
            worst=max(worst,err)
            X=t*(1-t)
            result[col]=mp.nstr(value/mpq(h*X*scale),33)
            total[col]+=value/mpq(h*X*scale)
        result['S']='0'
        out[name]=dict(projected=result,fraction=str(t),scale=str(scale),slope2=str(d))
    log('faces',list(out),worst)
    return dict(h=str(h),normalized_by_angular_mass=True,rows=out,max_scaled_gauss_error=worst,eta_leading_if_h1={k:mp.nstr(total[k],33)for k in colors}if h==1 else None)
def Pwrap(x):return x if isinstance(x,P)else P([x])
def test():
    sample=Q(19,50),Q(29,100),Q(12,25),[Q(11,100),Q(9,25),Q(53,100)]
    obj=[run(sample,h)for h in (Q(1),Q(13,10))]
    (root/'results/v9cone_face.json').write_text(json.dumps(dict(params=[str(u)for u in sample[:3]]+[[str(x)for x in sample[3]]],checks=obj),indent=2)+'\n')
if __name__=='__main__':test()

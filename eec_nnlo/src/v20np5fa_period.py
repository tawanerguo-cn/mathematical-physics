"""One complete angular/ray fibre of the ordered tree from finite Hermite jets."""
from flint import arb,arb_series,ctx
from v20np5fa_kernels import load,save
from v20np5fa_bivariate import fibre,key
from v20np5fa_curve import harmonic
from v20np5fa_hard import data
from v20np5fa_raycheck import direct,nodes
from mpmath import mp
from math import comb
import time

def number(s):
    a,_,b=str(s).partition('/')
    return arb(int(a))/int(b or '1')
def polynomial(f,x,reverse):
    t=arb_series([])
    for h in (f if reverse else reversed(f)):t=t*x+number(h)
    return t

def moments(blocks):
    y=[];j=[];jets=[]
    for l,(a,count)in enumerate(blocks):
        y.extend([a]*count)
        j.extend([l]*count)
        jets.append([((1+a)/(1-a)).log()]+[
            ((-1)**(k+1)/(1+a)**k+1/(1-a)**k)/k for k in range(1,count)])
    N=len(y)
    value=[jets[l][0]for l in j]
    tail=[value[-1]]
    for k in range(1,N):
        value=[jets[j[i]][k]if j[i]==j[i+k]else
               (value[i+1]-value[i])/(y[i+k]-y[i])for i in range(N-k)]
        tail.append(value[-1])
    tail.reverse()
    mu=[None]*(N-1)
    for k in range(N-2,-1,-1):
        mu[k]=(-1)**k*tail[0]
        if k:tail=[a*b+c for a,b,c in zip(y,tail,tail[1:]+[0])]
    return mu
def local(t,row,reverse,check=False):
    U,V,K,chi=[polynomial(f,t,reverse)for f in row['geometry']]
    den=1+t*t
    U/=den;V/=den;K/=den;chi/=den**2
    mid=(V+K/U)/2;dif=(K/U-V)/2
    assert float(dif[0])>0
    degree=(len(row['constant'][0])-1)+sum(2*(len(f[0])-1)for f in row['masses'].values())
    assert degree==len(row['numerator'][0])-1
    k=row['power']
    norm=polynomial(row['constant'][0],t,reverse)*mid**k
    blocks=[(arb_series([]),row['zero_knots']),(dif/mid,k)]
    for m,p in row['masses'].items():
        a=[polynomial(f,t,reverse)for f in p]
        if len(a)==2:
            h=a[0]+mid*a[1]
            blocks.append((dif*a[1]/h,2))
        else:
            h=a[0]+mid*(a[1]+mid*a[2])
            b=dif*(a[1]+2*mid*a[2])/h
            d=(b*b-4*dif*dif*a[2]/h).sqrt()
            blocks.extend([((b-d)/2,2),((b+d)/2,2)])
        norm*=h*h
    if check:print('roots',[(float(y[0]),n)for y,n in blocks],flush=True)
    mu=moments(blocks)
    p=[polynomial(f,t,reverse)for f in row['numerator']]
    powers=[arb_series([1])]
    for i in range(1,len(p)):powers.append(powers[-1]*mid)
    coef=arb_series([1]);result=arb_series([])
    for j in range(len(p)):
        result+=mu[j]*coef*sum(p[l]*powers[l-j]*comb(l,j) for l in range(j,len(p)))
        coef*=dif
    z=arb(str(row['z']))
    factor=number(row['J'])/(2*z*z*(1-z)*(z*K)**3*chi)
    return result*dif*factor/norm

def arcs(row,rev):
    U,V,K=([number(v)for v in f]for f in row['geometry'][:3])
    c=K[0]-U[0]*V[0]
    b=K[1]-U[1]*V[0]-U[0]*V[1]
    a=K[2]-U[2]*V[2]
    if rev:a,c=c,a
    d=b*b-4*a*c
    roots=[]
    if abs(float(a))<1e-30:
        if abs(float(b))>1e-30:roots=[-c/b]
    elif d>0:
        roots=[(-b-d.sqrt())/(2*a),(-b+d.sqrt())/(2*a)]
    loc=[arb(-1)]+sorted([t for t in roots if -1<t<1],key=float)+[arb(1)]
    for l,r in zip(loc,loc[1:]):
        h=(l+r)/2
        if (a*h+b)*h+c>0:yield l,r
def period(row,panels,terms,dps=118):
    old=ctx.dps,ctx.cap
    try:
        ctx.dps=dps;ctx.cap=terms
        v=arb(0)
        for rev in (False,True):
            for a,b in arcs(row,rev):
                h=(b-a)/(2*panels)
                for i in range(panels):
                    t=arb_series([a+(2*i+1)*h,h])
                    g=local(t,row,rev)/(1+t*t)
                    v+=h*sum(2*g[k]/(k+1)for k in range(0,terms,2))/arb.pi()
        return v
    finally:
        ctx.dps,ctx.cap=old

def projection(n,flags=15,tiny='1e-26',case='base'):
    with mp.workdps(50):
        c,z,raw=fibre(False,case)
        v0=[s if i>=4 or flags>>i&1 else mp.mpf(tiny)for i,s in enumerate(raw)]
        a,b,d=harmonic(c,z,v0,(0,1,2))[-1]
        centre=mp.zero;half=mp.pi
        L=mp.sqrt((a-d)**2+b*b)
        if a+d<=-L:return 0.
        if a+d<L:
            centre=mp.atan2(b,a-d)
            half=mp.acos(-(a+d)/L)
        x,w=nodes(n)
        v=0
        for t,h in zip(x,w):
            R,g=data(z,c,raw+[centre+half*t],flags,tiny)
            if R is not None:v+=h*float(g*half/mp.pi)*direct(R,n,2)/2
        return float(v)
def run(case='base'):
    flags=(3,7,11,15)if case=='separate'else (11,15)
    files={f:key(case,f)for f in flags}
    row=load(files[15])
    if case=='separate':
        assert row['chart'][10]==15 and row['chart'][5]==row['chart'][8]==0
    else:
        assert row['chart'][10]==6 and row['chart'][5]==4
    def diff(w):return sum((-1)**k.bit_count()*val for k,val in w.items())
    allv=[]
    for n,N in [(6,12),(8,18),(12,28)]:
        t=time.monotonic()
        vals={k:period(load(label),n,N,160)for k,label in files.items()}
        old=ctx.dps
        try:
            ctx.dps=60
            y=diff(vals)
        finally:ctx.dps=old
        print('series',n,N,y.str(32),'elapsed',time.monotonic()-t,flush=True)
        allv.append(dict(panels=n,terms=N,faces={k:v.str(35)for k,v in vals.items()},K15=y.str(35)))
    active=row['chart'][10]
    direct0={k:projection(40,k,case=case)for k in range(16)if k|active==15}
    direct1={k:projection(80,k,case=case)for k in range(16)if k|active==15}
    error=float(y)-diff(direct1)
    print('Gauss',diff(direct0),diff(direct1),'error',error,flush=True)
    assert max([abs(error)]+[abs(float(v)-direct1[k])for k,v in vals.items()])<2.e-11
    save('period'+(''if case=='base'else '_'+case),dict(source=files,terms=allv,Gauss40=direct0,Gauss80=direct1,
        difference=error,warning='One complete K15 angular/ray fibre. In this chart the omitted soft faces cancel exactly. Arb radii measure rounding only.'))
if __name__=='__main__':
    import sys
    for tag in (sys.argv[1:]or ['base']):run(tag)

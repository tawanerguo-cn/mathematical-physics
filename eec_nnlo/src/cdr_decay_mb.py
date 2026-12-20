"""Mellin-Barnes analytic continuation of the 55-pair PP decay family.
All source kinematics in cdr_decay5.py. Standalone *bare* coefficient, not additive to previous subsets.
"""
from mpmath import mp
from pathlib import Path
import time,json,sys
ROOT=Path(__file__).resolve().parents[1]
def ratio(h):
    return [16*h*(2*h-1)*(h*h+1)/((h-1)**2*(2*h+1)),
       -4*h*(2*h**4+3*h**3-31*h*h+28*h-6)/((h-2)*(h-1)**2*(2*h+1))]
def pref(h,z):
    return (mp.exp(mp.euler*(1-h))*mp.gamma(h)/mp.gamma(2*h))**3/h*mp.beta(2*h,h)/64*(z*(1-z))**(h-1)/mp.beta(h,h)
def integrals(h,zs,step=16,cut=14):
    # columns: angular H (no prefactor), ratios and couplings left outside
    D=2*h+2; l=2*h+2;c=2*h-3
    p=mp.mpf('2.5')
    C=mp.gamma(1+c)/mp.gamma(l+c)**2
    vals=[0 for z in zs]
    real=mp.im(h)==0
    for j in range(0 if real else -step*cut,step*cut+1):
        s=p+mp.j*j/step
        g=mp.gamma(s)/mp.gamma(1+c+s)*(mp.gamma(l-s)*mp.gamma(c+s))**2
        u=((c+s)/(c+s-1))*((l+c-1)/(l+c))
        v=(c+1)/(c+s+1)*((c+s)/(l+c))**2
        A=4*(D-2)**2*u+4*(D-4)*(D-2)
        B=8*(D-2)*(1+v)
        for k,z in enumerate(zs):
            t=(1-z)**(-s)*g*((1-z)*A+z*B)
            vals[k]+=mp.re(t)*(2 if j else 1) if real else t
    return [v*C/(2*mp.pi*step) for v in vals]
def exact(h,zs,step=16,cut=14):
    return [[t*pref(h,z)*a for a in ratio(h)] for z,t in zip(zs,integrals(h,zs,step,cut))]
def laurent(grid,n,step,cut,dps):
    with mp.workdps(dps):
        zs=list(map(mp.mpf,grid));r=mp.mpf(1)/64
        o=[[[mp.zero]*4 for _ in range(2)] for z in zs]
        assert n%2==0
        for k in range(n//2+1):
            e=r*mp.expjpi(mp.mpf(2*k)/n)
            if k==n//2:e=-r
            data=exact(1-e,zs,step,cut)
            for a,b in zip(o,data):
                for c,v in zip(a,b):
                    for j in range(4):c[j]+=mp.re(v*e**(3-j))*(1 if k in (0,n//2) else 2)/n
        return o
def run():
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    mp.dps=48
    t=time.time()
    a=laurent(grid,18,13,11,34)
    print('first',time.time()-t,flush=True)
    b=laurent(grid,30,21,15,48)
    out=[]
    for z,aa,bb in zip(grid,a,b):
        for label,u,v in zip(['FFf','FAf'],aa,bb):
            err=max(abs(x-y)/(1+abs(y)) for x,y in zip(u,v))
            print(z,label,*[mp.nstr(x,15) for x in v],mp.nstr(err,5),flush=True)
            out.append(dict(z=z,label=label,laurent=[mp.nstr(x,24) for x in v],change=float(err)))
    d=dict(status='Bare PP of all 55 pairs in (SL,SR,T1,T2,T3) on both primary lines. Not a physical coefficient.',
           units='a^3, Born, CDR, mu=Q, stripped, epsilon=(4-D)/2',powers=[-3,-2,-1,0],radius='1/64',
           points=out,schemes=['18 x 13 per unit height 11, 34 dps','30 x 21 per unit height 15, 48 dps'])
    (ROOT/'results/cdr_decay_pp.json').write_text(json.dumps(d,indent=2)+'\n')
    print('elapsed',time.time()-t)
if __name__=='__main__':run()

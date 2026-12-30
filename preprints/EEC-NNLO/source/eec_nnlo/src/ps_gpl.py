"""Mixed-detector all-angle GPL solution, finite nilpotent transport.
python-flint evaluates the coefficients, the power series truncation is *not*
included in Arb's rounding radius. Increase terms independently as a check.
"""
from pathlib import Path
from flint import arb,acb,ctx
import json
from math import ceil,log10
from collections import defaultdict
from functools import lru_cache

TABLE=json.loads((Path(__file__).resolve().parents[1]/'results/ps_gpl.json').read_text())
BASE=TABLE['basis']
N=len(BASE)
WT=[(i>=0)+(2 if m in ['X','Y','F'] else len(m)) for i,m in BASE]+[4,4,4]
ORDER=sorted(range(N+3),key=lambda i:WT[i])

def start(z):
    L=z.log()
    z2,z3=arb(2).zeta(),arb(3).zeta()
    c=-arb(5)/3
    def ct(i,m):
        if i>=0:
            if i!=1:return 0
            return {'g':z2,'rg':L*z2,'cg':L*z2,'gg':2*c*z2-2*z3}.get(m,0)
        if m in ['Y','F']:return 0
        if m=='X':return z2
        v=arb(1)
        for l in m:v*=c if l=='g' else L
        return v
    return [acb(ct(i,m)) for i,m in BASE]+[acb(0)]*3

def ode(z):
    p=acb(0,(1/z-1).sqrt())
    poles=[acb(0),acb(1),acb(1/z),1+p,1-p]
    @lru_cache(None)
    def pw(n):return p**n
    def ev(tx):
        return sum((pw(n)*h/k for n,h,k in tx),acb(0))
    def val(q):return ev(q[0])/ev(q[1])
    mat=[[] for _ in WT]
    P=[]
    for i,j,k,r in TABLE['connection']:
        assert WT[j]<WT[i]
        mat[i].append((j,k,r))
    for d in range(3):
        row=TABLE[str(d)]
        for i,k,c in row['Q']:mat[N+d].append((i,k,val(c)))
        P.append([(i,k,n,val(c)) for i,k,n,c in row['P']])
    return poles,mat,P

def transfer(poles,mat,base,step,nmax,initial=None,target=None,sing=None):
    """Acyclic row-by-row Frobenius recursion. When target is given solve for
    the regularized initial data using the value at the end of the step."""
    geom={}
    ratios=[None if k==sing else step/(q-base) for k,q in enumerate(poles)]
    logstep=abs(step).log() if sing is not None else arb(0)
    rows=[None]*len(mat)
    values=[None]*len(mat)
    null=acb(0)
    for i in ORDER:
        deg=WT[i] if sing is not None else 0
        y=[[null]*(nmax+1) for _ in range(deg+1)]
        for j,k,b in mat[i]:
            if k==sing:
                for d,v in enumerate(rows[j]):
                    y[d+1][0]+=b*v[0]/(d+1)
                    u=y[d]
                    for n in range(1,nmax+1):u[n]+=b*v[n]
            else:
                for d,v in enumerate(rows[j]):
                    key=(j,k,d)
                    if key not in geom:
                        c=ratios[k];s=null;seq=[]
                        for t in v[:-1]:
                            s=(s-t)*c
                            seq.append(s)
                        geom[key]=seq
                    u=y[d]
                    for n,e in enumerate(geom[key],1):u[n]+=b*e
        for d in range(deg,-1,-1):
            u=y[d]
            if d<deg:
                high=y[d+1]
                for n in range(1,nmax+1):u[n]=(u[n]-(d+1)*high[n])/n
            else:
                for n in range(1,nmax+1):u[n]=u[n]/n
        val=null
        for part in reversed(y):val=val*logstep+sum(part,null)
        if target is not None:
            y[0][0]=target[i]-val
        else:
            y[0][0]=initial[i]
        values[i]=val+y[0][0]
        rows[i]=y
    return values,rows

def solve(z,nmax):
    z=arb(str(z))
    if not (z>0 and z<1):raise ValueError('0<z<1 required')
    p,mat,P=ode(z)
    def extract(id,step,rows):
        res=[]
        for k,row in enumerate(P):
            v=rows[N+k][0][0]
            for i,j,n,c in row:
                if j==id:
                    if n<=0:v+=c*rows[i][0][-n]/step**(-n)
                else:v+=c*(p[id]-p[j])**n*rows[i][0][0]
            res.append(v)
        return res
    mid=arb('0.5')
    vals,row=transfer(p,mat,arb(0),mid,nmax,initial=start(z),sing=0)
    left=extract(0,mid,row)
    rad=min(1.,float(1/z-1))
    while float(1-mid)>.5*rad:
        delta=(1-mid)/2
        vals,_=transfer(p,mat,mid,delta,nmax,initial=vals)
        mid+=delta
    _,row=transfer(p,mat,arb(1),mid-1,nmax,target=vals,sing=1)
    right=extract(1,mid-1,row)
    a,b,c=[r-l for r,l in zip(right,left)]
    return a,2*b/3,8*(c-arb.pi()**2*a/6)/9

def components(z,digits=20,extra=0,debug=False):
    import mpmath as m
    old=ctx.dps
    try:
        with m.workdps(max(40,len(str(z))+5)):
            q=m.mpf(str(z))
            if not 0<q<1:raise ValueError('0<z<1 required')
            guard=int(m.ceil(-m.log10(min(q,1-q))))
        ctx.dps=digits+35+12*guard+extra
        n=ceil((digits+12+7*guard+extra)*log10(10)/log10(2))
        ans=solve(z,n)
        if debug:print(n,ans,flush=True)
        with m.workdps(ctx.dps):
            out=[]
            for v in ans:
                if not v.is_finite() or float(v.real.rad())>10.**(-digits) or float(abs(v.imag))>10.**(-digits):
                    raise ArithmeticError('insufficient precision for mixed contribution')
                out.append(m.mpf(v.real.mid().str(ctx.dps,radius=False)))
            return tuple(out)
    finally:
        ctx.dps=old

if __name__=='__main__':
    import sys,time
    for z in sys.argv[1:] or ['.5']:
        t=time.time()
        print(z,components(z,debug=True),'time',time.time()-t)

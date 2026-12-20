"""Beta moments of one and two primary propagators and Cauchy extraction for the PP family."""
from functools import lru_cache
from flint import acb,acb_poly,arb,ctx
import json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def B(a,b):return a.gamma()*b.gamma()*(a+b).rgamma()
def pref(h,z):
    return (h.gamma()/(2*h).gamma()*((1-h)*arb.const_euler()).exp())**3*B(2*h,h)*(z*(1-z))**(h-1)/(2*h*B(h,h))
def initial(h,steps):
    t=2*h
    s=B(t,t)*B(2*t,t)
    f=B(t,t)*B(t,2*t-1)
    total=f
    for n in range(steps):
        f=((n+1)*f+(2*t-1)*s)/(2*t+n)
        total+=f/(1<<(n+1))
        s*=(2*t+n)/(3*t+n)
    @lru_cache(None)
    def J(i,j,k):
        if i>0:return J(i-1,j,k)-B(t+i-1,t+j)*B(2*t+i+j-2,t+k)
        if k>0:return J(k,j,i)
        assert i==k==0
        if not j:return total
        idx=min(j, j-1 if j>0 else j+1)
        return 2*B(t,t+idx)*B(2*t+idx-1,t)-J(0,j-1 if j>0 else j+1,0)
    return J
def basis(h,grid,terms,jsteps):
    J=initial(h,jsteps)
    @lru_cache(None)
    def evalG(i,j,k,n,v):
        a,b,d=2*h+i,2*h+j,2*h+k
        A=a+b-n
        H=B(a,b)*B(A,d)
        if v==0:
            return [H*z.hypgeom_2f1(A,A,A+d) for z in grid]
        assert n==v==1
        f=J(i,j,k)
        coeff=[f]
        for g in range(terms):
            f=(A+g)*(g*f+A*H)/((g+1)*(b+d+g-1))
            coeff.append(f)
            H*=((A+g)**2)/((g+1)*(A+d+g))
        P=acb_poly(coeff)
        return [P(z) for z in grid]
    return evalG
def getpairs():
    return json.loads((ROOT/'results/v4r_angles.json').read_text())['pairs']
def exact(e,grid,terms=11000,jsteps=180,pairs=None):
    if pairs is None:pairs=getpairs()
    h=1-e
    grid=list(map(acb,grid))
    evalG=basis(h,grid,terms,jsteps)
    out={}
    for name,rows in pairs.items():
        tab=[acb(0) for z in grid]
        for (l,j,*key),num,den in rows:
            r=acb_poly(num)(e)/acb_poly(den)(e)
            for i,(z,g) in enumerate(zip(grid,evalG(*key))):
                tab[i]+=r*z**l*(1-z)**(2*h+j)*g
        out[name]=[t*pref(h,z) for t,z in zip(tab,grid)]
    return out
def groups(data):
    keys=list(data)
    def part(name,sel):
        data[name]=[sum(v) for v in zip(*(data[k] for k in keys if sel(*map(int,k.split('_')))))]
    part('same',lambda r,s:(r==0)==(s<11))
    part('opposite',lambda r,s:(r==0)!=(s<11))
    part('overlap_mi3_PPa',lambda r,s:r==5 and s>=13)
    part('total',lambda r,s:True)
    return data
def laurent(grid,n,dps,terms,jsteps,radius):
    ctx.dps=dps
    r=acb(1)/radius
    result={}
    for t in range(n//2+1):
        e=r*(acb(2*t)/n).exp_pi_i()
        weight=1 if t in (0,n//2) else 2
        vals=groups(exact(e,grid,terms,jsteps))
        for key,seq in vals.items():
            if key not in result:result[key]=[[arb(0)]*5 for z in grid]
            for row,v in zip(result[key],seq):
                for j in range(5):row[j]+=(v*e**(4-j)).real*weight/n
    return result
def run():
    grid=(ROOT/'data/nine_z.txt').read_text().split()
    configs=[[18,36,8300,130,64],[28,54,13500,200,80]]
    start=time.time()
    low=laurent(grid,*configs[0]);print(time.time()-start,flush=True)
    high=laurent(grid,*configs[1]);print(time.time()-start,flush=True)
    out={}
    err=0
    pole=0
    for k,arr in high.items():
        data=[]
        for z,a,b in zip(grid,arr,low[k]):
            assert all(t.is_finite() for t in a)
            diff=max(float(abs(t-u)/(1+abs(t))) for t,u in zip(a,b))
            err=max(err,diff)
            pole=max(pole,float(abs(a[0])))
            data.append(dict(z=z,laurent=[t.mid().str(26,radius=False) for t in a[1:]],change=diff))
        out[k]=data
    print('error, eps^-4',err,pole,out['total'][4])
    obj=dict(status='Bare CDR PP A1,B3 x both S,T currents, FAf. mu=Q, Born, a=alpha_s/(2 pi). Third group overlaps mi3.',powers=[-3,-2,-1,0],configs=configs,
        config_order='Cauchy count, dps, G truncation, J truncation, inverse radius',max_change=err,max_abs_eps_m4=pole,points=out)
    (ROOT/'results/v4r_pp.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':run()

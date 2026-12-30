"""Common 42-dimensional continuation of 20 physical PP interferences through the finite term."""
import v7ward_shift as sh
from v7ward_laurent import ctx,GRID, A,M,beta,prod,arb
from flint import acb_poly
from math import comb
from functools import lru_cache
from time import perf_counter as clock
import sys
def initial(h,m=42,step=7,terms=20):
    eta=h-1
    lam=3*h-7;c=2*h-4;R=2*h-5
    nodes=[m+step*i for i in range(terms+1)]; N=nodes[-1]
    @lru_cache(None)
    def wt(key,axis):
        x=key+(3 if axis==0 else 4)*eta
        W=[A(k)**(x+terms-1)/prod(k-l for l in nodes if k!=l) for k in nodes]
        tot=sum(W)
        return [(sum(W[(i-m)//step+1:])/tot).mid() if i>=m else A(1) for i in range(N)]
    g=A(1);su=g
    for k in range(N):
        g*=((k+eta)*(k+R))/((k+lam+2)*(k+1+R+N))
        su+=g
    tmp=beta(A(N+1),R)*su/(lam+1)
    src=beta(A(N),R)
    moment=[None]*N
    for n in reversed(range(N)):
        tmp=(((n+c+1-h)*tmp+src)/(n+c)).mid()
        moment[n]=tmp
        if n:src=(src*(n+R)/n).mid()
    @lru_cache(None)
    def radial(block,k):
        nu=h+1+k
        f=[moment[0] if block else 1/(R-1)]
        t=A(1)
        for n in range(1,N):
            t=t*(n-1+nu)/n
            f.append((t*moment[n] if block else f[-1]*(n-1+nu)/(n+R-1)).mid())
        return f
    data=M(42,1)
    for j in range(2):
        p=2*h+1;q=2*h-7+j;w=4*h-8+j;y=2*h+10
        g=1+j
        kw=wt(6,1)
        rows=[A(0) for _ in range(N)]
        row=beta(p,q)*beta(w,y)
        inv=[1/(p+q+j0) for j0 in range(N+m)]
        qq=[q+n for n in range(N)]
        for k in range(N):
            bnk=row*kw[k]
            for n in range(N if k<m else m):
                rows[n]+=bnk
                bnk=bnk*qq[n]*inv[n+k]
            row=(row*(p+k)*(w+k)*(g+k)*inv[k]/((w+y+k)*(k+1))).mid()
        for ell in range(6):
            d=int(ell%3!=0);block=ell//3
            nw=wt(-3+block-d,0)
            data[j*7+ell,0]=sum(x*y*z for x,y,z in zip(rows,nw,radial(block,d)))
        data[j*7+6,0]=rows[0]
    return data.mid()
def propagate(h,decomp,m,step,terms,n):
    L,H=decomp[4]
    L=L.mid();H=H.mid()
    I=M([[int(i==j) for j in range(42)] for i in range(42)])
    data=[initial(h,m,step,terms)]
    acc=data[0]
    def norm(x):return max(abs(y)for y in x.entries())
    err=float(norm(L*acc)/norm(acc))
    for i in range(1,n):
        y=(i*I-L).solve(-H*acc).mid()
        acc=(acc+y).mid()
        data.append(y)
    out={}
    center=A(0)
    for key in ('.01','.05','.1','.25','.5','.75','.875','.9','.95','.975','.9875','.99'):
        z=A(key);d=z-center
        new=M(42,1);drv=M(42,1)
        for k in range(n-1,-1,-1):
            drv=drv*d+new
            new=new*d+data[k]
        out[key]=new.mid()
        if key in ('.01','.05','.1','.25'):continue
        data=[new.mid(),drv.mid()]
        P=(1-z)*L-z*H;Q=-L-H
        for k in range(1,n-1):
            w=(P*data[k]-k*(1-2*z)*data[k]+Q*data[k-1]+(k-1)*data[k-1])/((k+1)*z*(1-z))
            data.append(w.mid())
        center=z
    return err,out
def polynomials():
    rows={}
    for j in (6,8,9,10,11,13,14,15):
        _,_,T=sh.a.channel(1,j)
        for k,v in T.items():
            rows.setdefault(k,[]).append((j,*v.row()))
    return rows
def sample(h,rows,params,grid=GRID):
    start=clock()
    E=1-h
    G=sh.project(h)
    err,points=propagate(h,G,*params)
    t1=clock()
    @lru_cache(None)
    def evalpol(a):return acb_poly(list(a))(E)
    R={k:[(j,evalpol(tuple(num))/evalpol(tuple(den)))for j,num,den in val] for k,val in rows.items()}
    out={}
    norm=((arb.const_euler()*E).exp()*h.gamma()/(2*h).gamma())**3/(2*h)
    norm*=beta(2*h,h)/beta(h,h)
    for key in grid:
        z=A(key)
        tr=sh.Transfer(h,z,vector=points[key],decomp=G)
        d={j:A(0) for j in (6,8,9,10,11,13,14,15)}
        for k,coeff in R.items():
            q=tr.integral(k[:7])[k[9],0]*z**k[7]*(1-z)**k[8]
            for j,x in coeff:d[j]+=q*x
        out[key]={j:val*norm*(z*(1-z))**(h-1)*(1-z)**(2*h) for j,val in d.items()}
    print('err',err,'timing',t1-start,clock()-t1,flush=True)
    return err,out
def contour(rows,dps,count,rad,params):
    ctx.dps=dps
    data={k:{} for k in GRID};errs=[]
    for i in range(count//2):
        e=A(0,arb.pi()*(2*i+1)/count).exp()/rad
        err,vals=sample(1-e,rows,params)
        errs.append(err)
        for k,row in vals.items():
            row['all20']=2*(sum(row.values())+row[6]+row[11])
            for j,x in row.items():
                t=data[k].setdefault(j,[arb(0)]*6)
                for a in range(6):t[a]+=2*(x*e**(5-a)).real/count
        print(count,i,flush=True)
    return dict(dps=dps,count=count,inverse_radius=rad,params=params,
                initial_residual=max(errs),
                laurent={k:{str(j):[x.mid().str(21,radius=False) for x in t] for j,t in row.items()}
                   for k,row in data.items()})

def run():
    from v7ward import ROOT,json
    file=ROOT/'results/v7ward_all.json'
    rows=polynomials()
    data=dict(note='Bare PP FAf 20 A2/B2 x S/T interferences. Columns [-5,...,0]. Index j denotes (1,j) alone, all20 includes multiplicities.',powers=list(range(-5,1)))
    data['coarse']=contour(rows,82,16,39,(54,9,25,125))
    file.write_text(json.dumps(data,indent=2)+'\n')
    data['fine']=contour(rows,106,22,53,(84,12,36,166))
    for k in GRID:print(k,data['fine']['laurent'][k]['all20'])
    file.write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':run()

"""Independent beta phase-space quadrature and an angular transfer cross-check."""
import json
from collections import defaultdict
from functools import lru_cache
import numpy as np
from scipy.special import roots_jacobi, gamma
from v20master_rr import read,kind,collect,evaluate,root,R,C,ctx,colors,masks,indices

def direct(entries,h,n):
    def nodes(a,b,r=0,t=0):
        z,w=roots_jacobi(n,b-t-1,a-r-1)
        x=(1+z)/2
        w*=x**r*(1-x)**t
        return x,w/w.sum()
    x,w0=nodes(2*h,2*h,1,2)
    v,w1=nodes(2*h,h,2,2)
    r,w2=nodes(h,h,1,0)
    x=x[:,None,None]
    v=v[None,:,None]
    r=r[None,None,:]
    Z=(r*(1-v)/(1-v*r)).reshape(n,n,1,1)
    u,ws=nodes(h,h,2,2)
    nu,wc=nodes(h-.5,h-.5)
    u=u[None,None,:,None]
    d=Z+(1-2*Z)*u-2*np.sqrt(Z*(1-Z)*u*(1-u))*(2*nu-1)
    @lru_cache(None)
    def angle(p,q,k,l):
        return np.sum((u**p*(1-u)**q*d**k*(1-d)**l)*ws[:,None]*wc,axis=(2,3))
    Q=x*v*r
    A=x-Q
    B=(1-x)*v
    m=(1-x)*(1-v)
    y=Q+B
    wt=w0[:,None,None]*w1[None,:,None]*w2
    mu=2*h+1
    M,w=nodes(3*h,2*h,3,0)
    unit=np.exp(-3*np.euler_gamma*(h-1))*gamma(h)**4*gamma(2*h)/(h*gamma(5*h)*gamma(4*h))
    @lru_cache(None)
    def scalar(e,a,p,q,k,l,f,j):
        G=angle(p,q,k,l)
        if j==0:
            Z0=0;Z1=Q*G;X=x*G
        elif j==1:
            Z0=Q*G;Z1=0;X=y*G
        else:
            Z0=A*angle(p+(j==2),q+(j==3),k,l)
            Z1=B*angle(p,q,k+(j==2),l+(j==3))
            X=m*G+Z0+Z1
        t0=X*x*y
        t1=Z0*y+Z1*x
        t2=Q*X
        fac=wt*Q**a*A**(p+q)*B**(k+l)*m**f/((1-y)**e.count(13)*(1-x)**e.count(14))
        c0,c1,c2=[np.sum(t*fac) for t in (t0,t1,t2)]
        # Average the boost axis as a unit vector with <n_i n_j>=delta_ij/mu.
        B0=(1+M)/2
        B1=(1-M)/2
        wM=w*M**(-3)*B1/2
        R0=np.sum(wM*(B0*B0*c0+(B1*B1*(c0-2*c2)+B0*B1*(2*c0-2*c1))/mu))
        R1=np.sum(wM*M*c2)
        return np.array([R0,R1])*unit
    out=defaultdict(lambda:np.zeros(2))
    for i,e,T in entries:
        for c,k,L,a,d0 in T:
            j,=[j for j,t in enumerate((3,6,8,9)) if L[t]=='1']
            power=tuple(int(L[t])-e.count(m) for t,m in zip(indices,masks))
            out[i,colors[c]]+=a/d0*(h-1)**k*scalar(e,*power,j)
    return out

def check13(h='6.375',orders=(12,22)):
    ctx.prec=370
    T=[row for row in read() if kind(row[1])=='mass13']
    exact=evaluate(collect(T),C(h)-1,280)
    D={f'{i}/{c}':dict(reference=[float(v.real) for v in val]) for (i,c),val in exact.items()}
    rel=[]
    for n in orders:
        t=direct(T,float(h),n)
        dif=[]
        for key,(u,v) in t.items():
            row=D['%d/%s'%key]
            row[str(n)]=[u,v]
            dif.extend(abs(x-y)/max(1.e-90,abs(y)) for x,y in zip((u,v),row['reference']))
        rel.append(max(dif))
    return dict(h=h,n=orders,max_relative=rel,rows=D)

def transfer11(b='.071',N=100):
    from v20cl_four import read4, compile4, short, core, B
    ctx.prec=280
    full=[row for row in read() if kind(row[1])=='v20cl']
    exact=evaluate(collect(full),C(b),N)
    b=C(b)
    h=1+b
    Y=core(h,N)
    pref=((-3*R.const_euler()*b).exp()*B(h,h)*(2*h+1).gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    ref=defaultdict(lambda:[C(0),C(0)])
    ids={e:i for i,e,T in full}
    for M,D in short(h,compile4(read4())).items():
        w,Z=Y(*M)
        for j in range(2):
            shift=C(1)/2**(3*N//5)
            a=pref*w*Z.beta(3*h-3+j+shift,h+shift,N+20)
            for (e,c),v in D.items():ref[ids[e],c][j]+=a*v
    assert set(ref)==set(exact)
    err=max(float(abs((x-y)/y)) for k in ref for x,y in zip(ref[k],exact[k]))
    return dict(b=str(b.real.mid()),N=N,pairs=len(ref),maximum_relative=err)

if __name__=='__main__':
    data=check13()
    print(data['max_relative'],flush=True)
    comp=transfer11()
    print(comp,flush=True)
    (root/'results/v20master_rr_check.json').write_text(
        json.dumps(dict(mass13=data,v20cl=comp),indent=1)+'\n', encoding='utf8')

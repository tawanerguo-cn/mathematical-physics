"""Contiguous shifts of the radial Appell integrals and their boundary values."""
from v20rb14_system import *
from v20rb9 import compact
from functools import cache
ell=AP([0,1]);x1=AP([1,-1]);der=AP([0,-1,1])
def predecessor(q,lo):
    k,p,n,a,b,d=q
    if n>1:return 'n',(k,p-1,n-1,a,b,d)
    if d>lo[5]:return 'd',(k-1,p+1,1,a,b,d-1)
    if k>lo[0]:return 'k',(k-1,p,1,a,b,d)
    if p>lo[1]:return 'p',(k,p-1,1,a,b,d)
    if a>lo[3]:return 'a',(k,p,1,a-1,b,d)
    if b>lo[4]:return 'b',(k,p,1,a,b-1,d)
    assert q==lo
    return None,None

def schedule(table):
    lo=limits14(table)
    paths={}
    for q in {t[0]for t in table}:
        while q not in paths and q!=lo:
            mode,p=predecessor(q,lo)
            paths[q]=mode,p
            q=p
    faces=set(q[:-1]for q in set(paths)|{lo})
    f0=(min(p for k,p,n,a,b in faces),1,min(a for k,p,n,a,b in faces),
        max(a+b for k,p,n,a,b in faces),max(k+p for k,p,n,a,b in faces))
    M=max(n+d-lo[5]for k,p,n,a,b,d in set(paths)|{lo})+2
    return lo,paths,f0,M

def theta_op(base,M):
    d=base.A.nrows()
    col=[[(j,AP([-base.B[j,i],base.A[j,i]+base.B[j,i]]))for j in range(d)if base.A[j,i]or base.B[j,i]]for i in range(d)]
    def theta(row):
        out=[]
        for i,p in enumerate(row):
            y=der*p.derivative()
            if M:y+=p*(M*x1)
            for k,a in col[i]:y+=a*row[k]
            out.append(y)
        return out
    return theta

def projection(h,plan,N):
    lo,paths,f0,M=plan
    F=fundamental(h,lo,N)
    U=master(h,f0,N)
    full=plus(F,U)
    dF=theta_op(full,M)
    dU=theta_op(U,0)
    @cache
    def boundary(p,n,a,l,T):
        if (p,n,a,l,T)==f0:return (AP([1]),AP([]),AP([]))
        if p>f0[0]:src=(p-1,n,a,l,T);r=2*h+p
        elif n>1:src=(p,n-1,a,l,T);r=C(n-1)
        elif T<f0[4]:src=(p,n,a,l,T+1);r=4*h+2+T
        elif l<f0[3]:src=(p,n,a,l+1,T);r=-2*h-l
        else:src=(p,n,a-1,l,T);r=1-h-a
        y=boundary(*src)
        return tuple(v+w*(1/r)for v,w in zip(y,dU(y)))
    @cache
    def phi(k,p,n,a,b):
        v=boundary(p,n,a,a+b,k+p)
        fac=mult(h,a)*mult(h,b)/mult(2*h,a+b)*factorial(n-1)/mult(4*h+2+k+p-n,n)
        return (AP([]),)*6+tuple(w*fac*(ell**(M-n))for w in v)
    @cache
    def step(q):
        if q==lo:return (AP([]),)*3+(ell**(M-1),)+(AP([]),)*5
        mode,src=paths[q]
        K,P,n,A,D,d=parameters(h,src)
        row=step(src)
        G=phi(*src[:-1])
        if mode=='n':
            return tuple(((n-d)*v+w)*(1/P) for v,w in zip(row,G))
        z=dF(row)
        if mode in ('k','p','d'):
            op=[ell*(w-v*d)-t for v,t,w in zip(row,z,G)]
            if mode=='d':
                F0=phi(*q[:-1])
                assert all(w[0].contains(0) for w in op)
                return tuple((v+AP(t.coeffs()[1:])*((P-1)/K))*(1/d)for v,t in zip(F0,op))
            if mode=='k':return tuple(v+t*(1/K)for v,t in zip(row,op))
            return tuple((v*(P-n)-t)*(1/P)for v,t in zip(row,op))
        op=[x1*(w-v*d)+t for v,t,w in zip(row,z,G)]
        if mode=='a':return tuple((v*A-t)*(1/(A+D))for v,t in zip(row,op))
        assert mode=='b'
        return tuple((v*D+t)*(1/(A+D))for v,t in zip(row,op))
    return full,step

def prepare(T):
    tab=compile14(T)
    return tab,schedule(tab)

def grouped(h,T,N,debug=False):
    tab,plan=T;lo,paths,f0,M=plan
    st=time.monotonic()
    full,step=projection(h,plan,N)
    if debug:print('seed',time.monotonic()-st,flush=True)
    @cache
    def wt(k,hp,l,w,n):
        return mult(2*h+1,k)*h**hp*mult(h+l,w-l)*(h-1)**n
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (key,power,(hp,l,d0)),row in tab.items():
        x,b,q,al,s,inv=power
        W=out[key,x+q,b,al-q,s,inv]
        for (i,c,n),v in row.items():W[i,c]+=v*wt(key[0],hp,l,d0,n)
    if debug:print('collect',len(out),time.monotonic()-st,flush=True)
    loX=min(x for k,x,j,a,s,v in out)
    loL=min(j for k,x,j,a,s,v in out)
    cols=defaultdict(lambda:[AP([])for i in range(9)])
    @cache
    def xm(x,j):return x1**(x-loX)*ell**(j-loL)
    for (k,x,j,al,s,inv),W in out.items():
        vec=step(k)
        for r in range(inv+1):
            poly=xm(x,j)*(comb(inv,r)*(-1)**r)
            if inv>1:raise ValueError
            for key,v in W.items():
                t=cols[al+r,s,key]
                d=poly*v
                for i,w in enumerate(vec):
                    if w:t[i]+=w*d
    if debug:print('shift',len(cols),time.monotonic()-st,step.cache_info(),flush=True)
    G=defaultdict(dict)
    for (al,s,key),Y in cols.items():
        for i,w in enumerate(Y):
            for j,v in enumerate(w.coeffs()):
                if v:G[j+loL-M,0,al,s,0][key,i]=v
    return full,dict(G),loX

def transfer14(h,T,N,angles=('0.5',),shift=None):
    ctx.prec=max(ctx.prec,480)
    h=h.mid()
    F,G,x=grouped(h,T,N)
    return outer_fast(F,G,x,h,N,angles,shift or '1e-20',reg='1e-17')

if __name__=='__main__':
    import sys
    from v20master_rr import collect,evaluate
    ids=tuple(map(int,sys.argv[1:]))or(138,)
    st=time.monotonic()
    T=data(ids)
    ctx.prec=490
    h=C('1.043')
    tab=prepare(T)
    lo,paths,f0,M=tab[1]
    print('compiled',lo,len(paths),f0,M,time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),h-1,142)
    for N,delta in [(136,'1e-12'),(193,'1e-17')]:
        full,G,x=grouped(h,tab,N,True)
        print('G',len(G),x,time.monotonic()-st,flush=True)
        V=outer_fast(full,G,x,h,N,('0.5','M1'),'1e-15',reg=delta)
        for k,r in V.items():print(k,r['0.5'].str(16),(r['M1']/ref[k][1]-1).str(9))
        print(time.monotonic()-st,flush=True)

"""Triangular IBP reduction of the two triple masses with a same-side edge."""
from v20rb7_twin import *
from v20rv_fuchs import eye,blocks,stack

def combine(d,k,w):
    if k in d:d[k]+=w
    else:d[k]=w

def shift(row,c=1,k=0,l=0):
    return {(s,i+k,j+l):v*c for (s,i,j),v in row.items()}

def clean(data):
    return {k:w for k,w in data.items()if w}

def descend(h,table,double=None,weighted=False,labels=None):
    T=table if weighted else raw_weights(table,h)
    keys=labels if weighted else sorted({v for x in T.values()for v in x})
    zero=lambda:Mat(len(keys),1)
    eta=2*h+1
    bucket=defaultdict(lambda:defaultdict(zero))
    if weighted:
        for (spec,k,l,a,s),val in T.items():
            p,v,u,w,m,n,I,J=spec
            if I<J:u,w,m,n,I,J=w,u,n,m,J,I
            bucket[I+J][(p,v,u,w,m,n,I,J),k,l,a,s]+=val
        T={}
    for (spec,(i,q,a,s,g)),d in T.items():
        p,v,u,w,m,n,I,J=spec
        if I<J:u,w,m,n,I,J=w,u,n,m,J,I
        row=Mat([[d.get(k,C(0))]for k in keys])
        for j in range(g+1):
            bucket[I+J][(p,v,u,w,m,n,I,J),i+q,0,a-q+j,s]+=row*((-1)**j*comb(g,j))
    res=defaultdict(zero)
    polar=defaultdict(zero)
    for layer in range(max(bucket),-1,-1):
        for ((p,v,u,w,m,n,I,J),k,l,a,s),val in bucket.pop(layer).items():
            def lower(p0,v0,u0,w0,m0,n0,b=k,L=l):
                res[('B',p0,v0,u0,w0,m0,n0),b,L,a,s]+=val
            if I>=2:
                z=val/(I-1)
                res[('F',p+J,v,w,u,n),k,l+1-I,a,s]+=z
                for p0,u0,c in ((p,u,h+u-m-1+eta+p+I-1),(p,u+1,-(6*h+u+w+v)),(p+1,u,-eta-p)):
                    args=(p0,v,u0,w,m,n,I-1,J)if I-1>=J else (p0,v,w,u0,n,m,J,I-1)
                    bucket[layer-1][args,k,l,a,s]+=z*c
            elif I==0:
                lower(p,v,u,w,m,n)
            elif J==0:
                # R^m S^n/(1-xR) = x^-m S^n/(1-xR) + polynomial.
                for r in range(m):res[('B',p,v,u,w,r,n),k-m+r,l,a,s]-=val
                b=k-m
                for j in range(n+1):
                    polar[(p-j,v,u,w),b,l,a,s]+=val*((-1)**j*comb(n,j))
                    for y in range(j,n):
                        res[('B',p-j,v,u,w,0,n-y),b,l,a,s]+=val*((-1)**j*comb(y,j))
            elif double is not None:double[(p,v,u,w,m,n),k,l,a,s]+=val
            else:raise ValueError('paired poles')
    return keys,res,polar

def canonical(h,polar,res,forced=None):
    # Normalize each simple-pole residue at R=1/x. A,D are integer offsets.
    eta=2*h+1
    p0=max(t[0][0]for t in polar)
    v0=min(t[0][1]for t in polar)
    u0=min(t[0][2]for t in polar)
    d0=min(t[0][3]+t[0][0]-p0 for t in polar)
    u0=min(u0,d0-1,-6)
    if forced is not None:p0,v0,u0,d0=forced
    zero=lambda:0*next(iter(res.values()))
    a0=defaultdict(lambda:defaultdict(zero))
    for key,z in polar.items():
        (p,v,u,d),k,l,a,s=key
        a0[v-v0+p0-p][key]+=z
    pol=defaultdict(lambda:defaultdict(zero))
    for layer in range(max(a0),-1,-1):
        for ((p,v,u,d),k,l,a,s),val in a0.pop(layer).items():
            if not layer:
                for j in range(d-d0+1):
                    pol[u+j][k,l,a,s]+=val*(comb(d-d0,j)*(-1)**j)
                continue
            if v>v0:
                P=eta+p;nu=4*h+v-1
                f=(nu+1)/(nu+2-P)
                pp,vv,dd=p,v-1,d
                res[('B',p+1,v,u,d,0,0),k,l,a,s]-=val*P/(nu+2-P)
            else:
                P=eta+p+1;nu=4*h+v
                f=(1-P)/(nu+2-P)
                pp,vv,dd=p+1,v,d-1
                res[('B',pp+1,v+1,u,dd,0,0),k,l,a,s]+=val*P/(nu+2-P)
                res[('B',pp,v,u,d,0,1),k,l,a,s]+=val
            res[('B',pp,vv,u+1,dd,0,0),k-1,l,a,s]-=val*f
            a0[layer-1][(pp,vv,u,dd+1),k,l,a,s]+=val*f
            a0[layer-1][(pp,vv,u+1,dd),k-1,l,a,s]+=val*f
    for j in range(max(pol),u0+1,-1):
        u=j-2
        A=h+u;D=h+d0;nu=4*h+v0;P=eta+p0;g=A+D+nu+1
        for (k,l,a,s),val in pol.pop(j).items():
            c=val/g
            pol[u][k+1,l-1,a,s]+=c*A
            pol[u+1][k,l,a,s]+=c*(A+nu+1)
            pol[u+1][k+1,l-1,a,s]-=c*(A+D)
            pol[u+1][k,l-1,a,s]+=c*(1-P)
            res[('B',p0,v0,u+1,d0,0,0),k,l-1,a,s]-=c*(A+nu+2-P)
            res[('B',p0,v0,u+2,d0,0,0),k,l-1,a,s]+=val
            res[('B',p0+1,v0,u+1,d0,1,0),k+1,l-1,a,s]+=c*P
    for j,d in pol.items():
        assert j in (u0,u0+1)
        for (k,l,a,s),v in d.items():res[('T',j-u0),k,l,a,s]+=v
    return p0,v0,u0,d0

def forcing(h,seed):
    p,v,u,d=seed
    P=2*h+1+p;A=h+u;D=h+d;nu=4*h+v
    F0=('F',p,v,d,u,0)
    F1=('F',p,v,d,u+1,0)
    Q1=('B',p,v,u+1,d,0,0)
    Q2=('B',p,v,u+2,d,0,0)
    Q3=('B',p+1,v,u+1,d,1,0)
    return [(F0,0,0,-1,1),(F1,1,0,-1,1),(Q1,1,0,-1,A+nu+2-P),
            (Q2,1,0,-1,-(A+D+nu+1)),(Q3,1,1,-1,-P)]

def face_specs(index):
    if index[0]=='U':
        _,p,v,a,d,n=index
        yield (p,n+1,a-n-1,a+d-n-1,v+n),1
        return
    if index[0]=='F':
        _,p,v,a,d,m=index
        for k in range(m+1):yield (p,k+1,a-k-1,a+d-k-1,v+k),(-1)**k*comb(m,k)
    else:
        assert index[0]=='B'
        yield from to_face(*index[1:])

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or (357,)
    ctx.prec=280
    h=C('1.043')
    start=time.monotonic()
    tab=compile2(inputs(ids))
    print('tab',len(tab),time.monotonic()-start,flush=True)
    keys,res,pol=descend(h,tab)
    print('descend',len(res),len(pol),time.monotonic()-start,flush=True)
    seed=canonical(h,pol,res)
    print('seed',seed,len(res),time.monotonic()-start,flush=True)
    print('terms',Counter(k[0][0]for k in res))
    print('powers',[(min(x),max(x))for x in zip(*(k[1:] for k in res))])
    print('kernels',len({k[0]for k in res}))





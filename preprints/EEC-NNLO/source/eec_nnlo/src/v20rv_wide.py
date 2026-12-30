"""All angles and endpoint-FP weights, 216 box row-pairs. Contour in s_i-e_i."""
from v20rv_angles import *
def nodes(b,M,taps,limit):
    gl=[arb.legendre_p_root(M,i,weight=True)for i in range(M)]
    panels=[(0,.5),(.5,1.5),(1.5,3.5),(3.5,7.5),(7.5,15.5)]
    while panels[-1][1]<limit:
        a=panels[-1][1];panels.append((a,min(2*a,limit)))
    real=b.imag==0
    for a,d in panels:
        for u,w in gl:
            for sign in ((1,) if real else (1,-1)):
                s=C('3.5',sign*(u*(d-a)+a+d)/2)
                yield s,w*(d-a)/(4*C.pi()),None,None,real
    for slope,nn,sgn in [(2,[4,5],1),(3,[4],1),(4,[2,3],-1),
                         (5,[2,3],-1),(6,[1,2,3],-1)]:
        for n in nn:
            for k in range(taps//2+1 if real else taps):
                r=b*(C(0,2*k)*C.pi()/taps).exp()/128
                paired=real and k not in (0,taps//2)
                yield n+slope*b+r,sgn*r/taps,n,slope,paired
def samples(b,den,num,rec,s,N,n,slope):
    v=fastbases(b,s,N+48)
    v1=[(sum(w(s)*a for w,a in zip(row,v))/d(s)).mid()for d,row in rec]
    for i in range(3):
        t=s+int(i==0)
        W=v1 if i==0 else v
        coeff=[sum(num[j,i,c](t)*W[j]for j in range(5))/den(t) for c in colors]
        A=pieces(b,s,i,N)
        if slope==4:
            # K_i has poles here only in the second left branch.
            A[0]=(A[0][0],P([]))
        anchor=[n-4+int(i==2)if n is not None else None,-1,0,3-n if n is not None else None]
        yield coeff,projected(A,b,anchor)
def wide(b,N=92,M=14,taps=8,limit=15.5,verbose=False):
    den,num,rec=params(b)
    out=Mat(len(observables),len(colors))
    t0=time.time()
    for j,(s,w,n,m,pair) in enumerate(nodes(b,M,taps,limit)):
        for row,f in samples(b,den,num,rec,s,N,n,m):
            q=(Mat([[x*w]for x in f])*Mat([row])).mid()
            if pair:
                q=Mat([[2*x.real for x in a]for a in q.tolist()])
            out+=q
        if verbose and j%30==0:print(j,n,m,round(time.time()-t0,2),flush=True)
    g=b.gamma()**2*(2*b).rgamma()*norm(b)
    return {k:{c:v*g for c,v in zip(colors,row)} for k,row in zip(observables,out.tolist())}
if __name__=='__main__':
    ctx.prec=260
    b=C('.024')
    X=wide(b,88,15,8,verbose=True)
    ref=json.loads((root/'results/v20rv_bpoints/n16_r0.024_N108_M15_t10_j0.json').read_text(encoding='utf-8'))['values']
    print({k:{c:v.str(11)for c,v in row.items()}for k,row in X.items()},flush=True)
    print('midpoint',[(X['0.5'][c]/C(*ref[c])-1).str(7)for c in colors],flush=True)


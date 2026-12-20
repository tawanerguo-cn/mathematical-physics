"""Exact fixed-angle density by bounded angular transport followed by joint RR projection."""
from v18face import *
def transform(ex,s,order,z,detail=False):
    z=T(z);assert 0<z<1
    L=len(lookup(tuple(ex),order)[1])-1
    if L<0:return
    # Truncated Taylor algebra. Strip the two soft energies before forming angular distances.
    ax=np.array([min(d for d,p in zip(ex,edges)if i in p)for i in range(5)])
    dx=[d-ax[i]-ax[j] for d,(i,j)in zip(ex,edges)]
    n=max(dx)+L+1
    one=np.zeros(n,dtype=T);one[0]=1
    def mul(*args):
        a=args[0]
        for b in args[1:]:a=np.convolve(a,b)[:n]
        return a
    def inv(x):
        a=one/x[0]
        for i in range(1,n):a[i]=-np.dot(x[1:i+1],a[i-1::-1])/x[0]
        return a
    def sqrt(x):
        a=one*np.sqrt(x[0])
        for i in range(1,n):a[i]=(x[i]-np.dot(a[1:i],a[1:i][::-1]))/(2*a[0])
        return a
    def shift(a,m):return np.pad(a,(m,0))[:n]
    Y=[mul(np.pad(p,(0,n))[:n],inv(np.pad(q,(0,n))[:n]))for p,q in s]
    X=[sum(shift(y,d-ax[i])for p,y,d in zip(edges,Y,ex)if i in p)for i in range(5)]
    S=sum(shift(y,k)for y,k in zip(Y,ex))
    R=list(map(inv,X));cos=np.zeros((5,5,n),dtype=T)
    for i in range(5):cos[i,i]=one
    for (i,j),d,y in zip(edges,dx,Y):
        cos[i,j]=cos[j,i]=one-2*shift(mul(S,y,R[i],R[j]),d)
    for a,b in edges:
        if ax[a]+ax[b]:continue
        t=(one-cos[a,b])/2
        u=(t[0]-T('.04'))/T('.92')
        if not 0<u<1:continue
        H=smooth(u);psi=H*(1-H)*(1/u**2+1/(1-u)**2)/T('.92')
        if not psi:continue
        r2=np.sqrt(z*(1-t[0])/(t[0]*(1-z)))
        A=(1/r2-1)*inv(one-t)/4
        B=(r2-1)*inv(t)/4
        c=cos[a]+cos[b];d=cos[a]-cos[b]
        def gram(i,j):return cos[i,j]+mul(A,c[i],c[j])+mul(B,d[i],d[j])
        r=[sqrt(gram(i,i))for i in range(5)]
        N=mul(sum(shift(mul(w,x),m) for w,x,m in zip(r,X,ax)),inv(S))/2
        sj=[]
        for (i,j),m in zip(edges,dx):
            p=mul(X[i],X[j],mul(r[i],r[j])-gram(i,j),inv(S),inv(N),inv(N))/2
            assert not m or np.max(np.abs(p[:m]))<1e-9*(1+abs(p[m]))
            assert p[m]>0
            sj.append((p[m:],one))
        y=[k[0]*w[0]/(N[0]*S[0])if m==0 else 0 for k,w,m in zip(X,r,ax)]
        jac=N[0]**(-7)/prod(w[0]for i,w in enumerate(r)if i not in (a,b))
        wt=psi*t[0]*(1-t[0])*y[a]*y[b]*jac/(2*z*(1-z))
        ii=edges.index((a,b))
        assert abs(sj[ii][0][0]/S[0]/y[a]/y[b]-z)<1.e-12
        yield (wt,-8*np.log(N[0]),sj)+(((a,b),t[0],jac,N[0]),)*detail
def run():
    from v18tensor import mp,sample,circle
    mp.dps=35
    point=[.43,.53,.46,.56,.42,.34,.39,.61,.65]
    # Independent inverse map and Jacobian composition in the interior.
    L=trees[0]
    D,p,ex,s,J=expand(L,[.37,.41,.53,.42,.67,.34],np.zeros(6,int),(.2,.3,-.47))
    err=0;count=0
    for z in ('.01','.5','.99'):
        for w,g,A,(pair,t,j,N)in transform(ex,s,0,z,True):
            # inverse cannot use a compact original-angle weight at z=.01/.99
            if z!='.5':continue
            B=next(b for b in transform(ex,A,0,t,True)if b[3][0]==pair)
            dev=max(abs(a[0]/v[0]*q[0]-1) for (a,r),(v,q)in zip(B[2],s))
            err=max(err,dev,abs(j*B[3][2]-1),abs(g+B[1]));count+=1
    print('inverse',count,err,flush=True)
    assert err<1e-12 and count>0
    i=5;sec=list(sectors())[i];z='.5'
    f=sample(sec,point,z)
    a=circle(f,22,'.02');b=circle(f,30,'.013')
    dev=max(abs(x-y)/(1+abs(y))for c in b for x,y in zip(a[c],b[c]))
    print('finite',dev,[float(x)for x in b['FAA']],flush=True)
    assert dev<mp.mpf('1e-13')
    (root/'results/v18flow.json').write_text(json.dumps(dict(scope='Local angular RR integrand, b^-4 to finite',inverse_count=count,inverse_error=float(err),sector=i,point=point,z=z,values=b,circle=dev),default=str,indent=1)+'\n')
if __name__=='__main__':run()

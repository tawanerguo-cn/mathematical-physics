"""Dyadic rational roll elimination. Frequency cap 32 in the equilateral example."""
from v11angquad import *
from scipy.fft import fft,ifft
def fold(F):
    # F alpha,d+1 components,N uniform roll samples; mode |k| < N/4.
    for level in range(10):
        scale=F[:,0].mean(axis=-1)
        F=F/scale[:,None,None]
        rad=np.max(np.abs(F[:,0]-1))
        if rad<5e-14:break
        G=F*np.roll(F[:,:1],F.shape[-1]//2,axis=-1)
        Y=fft(G,axis=-1)/G.shape[-1]
        F=ifft(np.take(Y,2*(np.arange(G.shape[-1])-G.shape[-1]//2),axis=-1,mode='wrap')*(abs(np.arange(G.shape[-1])-G.shape[-1]//2)<G.shape[-1]//4),axis=-1,norm='forward').real
        # shifted by N/2
        F[:,:,1::2]*=-1
    assert rad<1e-10,(rad,level)
    return F[:,1:].mean(axis=-1),level,rad
def evaluate(t,n,degree=2):
    # degree=2 or 3, N common numerator harmless at all other poles
    m,p=27,20
    alpha=(np.arange(n)+.5)*pi/n
    beta=2*pi*np.arange(128)/128
    y=np.cos(alpha)[:,None];d=np.cos(beta)[None,:]
    u=1-2*t;w=2*sqrt(t*(1-t))
    h=1-2*float(T);ss=sqrt(1-h*h)
    v=sqrt(3)*w*d;g=h*u+ss*w*y
    j=sqrt(3)*((h*w-ss*u*y)*d+ss*np.sin(alpha)[:,None]*np.sin(beta)[None,:])
    def powers(q,k):
        return np.cumprod(np.concatenate((np.ones(q.shape+(1,)),np.broadcast_to(q[...,None],q.shape+(k-1,))),axis=-1),axis=-1)
    N=(powers(g[:,0],m)@(powers(np.asarray(u),m)@tensor()).reshape(m,-1)).reshape(n,6,p,p)
    num=np.einsum('abk,abik->aib',powers(j,p),np.einsum('acik,bi->abck',N,powers(v[0],p), optimize=True),optimize=True)
    vals=[float(c),*(float(a)*x for x in [(1-u)/3,(2+u-v)/6,(2+u+v)/6,(1-g)/3,(2+g-j)/6,(2+g+j)/6]),*[float(S)/3]*3]
    M={m:sum(x for x,(i,k) in zip(vals,edges) if m>>i&1 and m>>k&1)for m in dep}
    e=np.broadcast_arrays(*vals[1:7])
    den=sum(prod(e[:i]+e[i+1:])**degree for i in range(6))*prod(M[m] for m in dep if m.bit_count()>2)**2*e[0]**2
    for i,(E,q) in enumerate(read()):
        mask=(Counter({m:2 for m in dep})-Counter(E)).elements()
        num[:,i]*=prod(M[m]for m in mask)*prod(e[1:])**(degree-2)
    F=np.concatenate((den[:,None],num),axis=1)
    vals,lvl,rad=fold(F)
    return 6*t*np.mean(vals,axis=0),lvl,rad
def summary(n,degree=2):
    ref=json.loads((root/'results/v11angface.json').read_text())
    p,f=np.array([ref[k]for k in cols]).T
    x,w=roots_legendre(n)
    rows,l,r=zip(*(evaluate(t,n*2,degree) for t in (1+x)/2))
    v=f+(w/(x+1))@(np.array(rows)-p)
    log(n,degree,v,max(l),max(r))
    return dict(n=n,degree=degree,val=v.tolist(),fold=max(l),rad=float(max(r)))
if __name__=='__main__':
    np.set_printoptions(precision=12)
    d=dict(colors=cols,direct=[run(48),run(72)],folded=[summary(n,l)for n,l in [(24,2),(48,2),(60,3),(82,3)]])
    (root/'results/v11ang.json').write_text(json.dumps(d,indent=1)+'\n')

"""Independent local checks of Gram additivity, Mellin slopes and floating-point tails."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from v20cmlc_rqmc import *
def partial(S,T):
    e=S.sum(1)
    def gram(t):return np.linalg.det(S[np.ix_(t,t)])/np.prod(e[list(t)])
    return 3*gram(T)-.75*sum(gram(T+(i,))for i in range(len(e))if i not in T)
def local():
    rng=np.random.default_rng(4016)
    add=[];ang=[];pole=[];invariant=[]
    for c in charts(False):
        x=rng.uniform(.15,.85,8)
        u=trace(c,x)
        S=np.zeros((5,5));S[np.triu_indices(5,1)]=u[:10]
        S+=S.T
        e=S.sum(1)
        q=tuple(map(int,c[:3]))
        ang.append(abs(u[11]-partial(S,q)))
        A=np.array(list(combinations(range(5),3)))
        ctot=sum(partial(S,tuple(p))for p in A)
        ref=1.5*np.sum(S*(1-S/np.outer(e,e)))
        invariant.append(abs(ctot-ref))
        for j in range(5):
            w=rng.uniform(.07,.93)
            cols=list(range(5))+[j]
            s=S[np.ix_(cols,cols)]
            p=np.ones(6);p[j]=w;p[-1]=1-w
            s=s*np.outer(p,p)
            if j not in q:add.append(abs(partial(s,q)-u[11]))
            else:
                r=tuple(5 if k==j else k for k in q)
                add.extend((abs(partial(s,q)-w*u[11]),abs(partial(s,r)-(1-w)*u[11])))
        for k in range(4):
            if c[10]>>k&1:
                z=x.copy();z[k]=1e-20;a=trace(c,z)[14]
                z[k]=1e-24;b=trace(c,z)[14]
                pole.append(abs((b-a)/np.log(1e-4)-c[11+k]))
    return dict(triplets=len(ang),projector=max(ang),pair_sum=max(invariant),splits=len(add),additive_max=max(add),
                active_axes=len(pole),slope_max=max(pole),L0_exact='4*pi**2-33',L0_error=abs(float(tree_values()[0])-(4*np.pi**2-33)),
                L0_to_L4_grid=max(abs(float(a)-float(b))for a,b in zip(tree_values(),tree_values(n=96))))
def tails(blocks):
    out=[]
    for tag,first,num in blocks:
        rows=[load(f'v20cmlc_{tag}_{s}')for s in range(first,first+num)]
        m=rows[0]
        X=np.array([p for r in rows for p in r['points']])
        x,J=change(X,m['hard'],m['ang'],m['root'])
        def get(t,long):
            y=density(x,mode=m['mode'],pr=m['pr'],px=m['px'],tail=m['tail'],tiny=t,extended=long)
            return (y.sum(1)*J[:,None])[:,3:]/2**m['n']
        a=get(1e-26,False);b=get(1e-33,True);c=get(1e-22,True)
        assert np.isfinite(a+b+c).all()
        out.append(dict(tag=tag,points=len(x),max_peak=np.max(abs(a),0).tolist(),max_displacement=np.max(abs(a-b),0).tolist(),
                        max_displacement18=float(np.max(abs((a-b)@[18,1]))),max_tiny18=float(np.max(abs((b-c)@[18,1])))))
    return out
if __name__=='__main__':
    a=local()
    print(a,flush=True)
    assert max(a[k]for k in ('projector','pair_sum','additive_max','slope_max','L0_error'))<1e-7
    rows=[(v.split(',')[0],*map(int,v.split(',')[1:]))for v in sys.argv[1:]]
    t=tails(rows)
    print(t,flush=True)
    save('diagnostics',dict(local=a,tails=t))


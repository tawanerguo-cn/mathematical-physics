"""Nine-angle min^{2b} insertion W. Coefficients in b=-epsilon."""
from v14weld import evaluator,parts,projection,np,mp,series,root,json,pts
from v15joint_integral import tsplit,tail
def radial(z,b):
    p=projection(z,-b)
    k=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    l,h,a=[p(x) for x in [(0,0,0),(1,0,0),(0,1,0)]]
    internal,ext,ds,*_=np.asarray(evaluator()(*parts(b),l,h,a),object).reshape(5,5)
    coll=b*(internal/2+(ext+ds)/3)
    out=[mp.zero]*5
    # indices on H,A,B
    for i,(f,n) in enumerate([(2,-1),(0,1),(0,1)]):
        for j,(g,m) in enumerate([(2,-1),(0,1),(0,1)]):
            v=p(tuple(3*int(i==a)+int(j==a)for a in range(3)))/6
            out[0]+=v*f*g
            out[1]+=v*(f*m+n*g)
            out[2]+=v*n*m
        v=p(tuple(4*int(i==a)for a in range(3)))/15
        out[1]+=v*f;out[2]+=v*n
    return [k*(v+w)for v,w in zip(out,coll)]
def angles(z,n):
    out=np.zeros(5)
    for t,k,w in tsplit(z,n):
        den=(1-z)+z*k
        v=[z*t*k/den,(1-z)*t/den,k]
        wt=w*(t*k)**2/(2*den**3)
        g=[]
        for i in range(3):
            H,A,B=v[i:]+v[:i]
            g.append(tail(A/H,B/H,n)+tail(B/H,A/H,n))
        for i in range(3):
            H,A,B=v[i:]+v[:i]
            p=(2*H+A*A+B*B)/(A*B)
            f=2*g[i];a=sum(g)-f
            out[:3]+=p*wt*np.array([f,a+.8*f,.8*a])
    return out
def point(z):
    mp.dps=32
    y=series(lambda b:radial(mp.mpf(str(z)),b),22,'.013')[:,:3]
    d=angles(z,38);c=angles(z,60)
    ref=pts('v11residual')[z]
    h=np.array(ref[max(ref,key=int)]['W0_NLO'])
    y[:,2]+=c+h
    err=max(abs(d-c)/(1+abs(c)))
    transfer=y*(np.pi**2/6);transfer[:,2]+=np.pi**4/180*y[:,0]
    return dict(transfer=transfer.tolist(),exact_model=y.tolist(),geometry=c.tolist(),regular=h.tolist(),variation=float(err))
def compare(data):
    ref=pts_raw=json.loads((root/'results/v16joint_sector.json').read_text())
    for z,v in data.items():
        y=np.array(v['exact_model'])
        r=ref[str(z)]
        v['error']={n:np.max(abs(y-x)/(1+abs(y)),axis=0).tolist() for n,x in r.items()}
        print(z,v['error'],flush=True)
if __name__=='__main__':
    from multiprocessing import Pool
    evaluator()
    with Pool(2) as pool:
        zs=sorted(pts('v11residual'))
        data=dict(zip(zs,pool.map(point,zs)))
    if (root/'results/v16joint_sector.json').exists():compare(data)
    (root/'results/v16joint_weight.json').write_text(json.dumps(data,indent=1)+'\n')

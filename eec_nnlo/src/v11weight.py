"""All non-singlet dipole powers multiplying the four-parton CDR cut."""
from v9cone_b import code,ROOT,prod,comb,C,subprocess,time,json,sys
from v4b_tree import ordered,trace,K,pairs,F
from itertools import combinations,permutations,product
import numpy as np
path=ROOT/'build/w11'
def delta():
    a,b,c,d,e,f=C.gens()
    m=tuple(C.gens()[pairs.index(e)] if e in pairs else C.constant(0) for e in combinations(range(5),2))
    U=b+c+f;V=d+e+f
    M={5:b,6:d,9:c,10:e,12:f,13:U,14:V}
    vals=[C.constant(0) for i in range(4)]
    for p,sign in [((2,3),-1),((3,2),1)]:
        for u,v in product(ordered(*p),repeat=2):
            for n,P,dn in trace(u,v):
                z=sign*P.compose(*m)*prod(x**(2-dn.count(k))for k,x in M.items())
                for j in range(n+1):vals[j]+=comb(n,j)*4**(n-j)*(-2)**j*z
    out='inline void delta(T a,T b,T c,T d,T e,T f,T*out){ T I=1/(128*b*c*d*e*f*sq((b+c+f)*(d+e+f)));\n'
    def horner(D):
        if not D:return '0'
        k=max(range(6),key=lambda i:sum(t[i]>0 for t in D))
        if not any(t[k] for t in D):return str(next(iter(D.values())))
        a={};b={}
        for t,v in D.items():
            u=list(t);u[k]-=1
            if t[k]:a[tuple(u)]=v
            else:b[t]=v
        return 'abcdef'[k]+'*('+horner(a)+')+('+horner(b)+')'
    for j,P in enumerate(vals):
        p,r=divmod(P,b*c*d*e*f)
        assert not r
        assert p==-p.compose(a,c,b,e,d,f)
        out+='out[%d]=I*(%s);\n'%(j,horner(dict(p.terms())))
    return out+'}\n'
def build():
    path.mkdir(exist_ok=True,parents=True)
    # Keep the cubic term of the integrable exchange for the pointwise check.
    import inspect,v9cone_b
    ns=dict(vars(v9cone_b))
    exec(inspect.getsource(code).replace('if tag==4 and j>2:continue',''),ns)
    h=code(3)+ns['code'](4)+delta()
    (path/'w.hpp').write_text(h)
    subprocess.run(['g++','-I'+str(ROOT/'src'),'-I'+str(path),'-march=native','-O3','-std=c++17',str(ROOT/'src/v11weight.cpp'),'-o',str(path/'w')],check=True)
def point(z,n):
    a=subprocess.check_output([str(path/'w'),str(z),str(n)])
    arr=np.array(list(map(float,a.split()))).reshape(5,5)
    assert np.isfinite(arr).all()
    return arr.tolist()
if __name__=='__main__':
    if '--reuse' not in sys.argv:build()
    from concurrent.futures import ThreadPoolExecutor
    out={}
    with ThreadPoolExecutor(2) as pool:
        keys=['0.50','0.10','0.90','0.25','0.75','0.05','0.95','0.01','0.99']
        for n in list(map(int,sys.argv[1:3])) or [12,18]:
            t=time.monotonic()
            for z,p in zip(keys,pool.map(lambda v:point(v,n),keys)):
                out.setdefault(z,{})[str(n)]=p
                print(z,n,round(time.monotonic()-t,2),p[0],flush=True)
    (ROOT/'results/v11weight.json').write_text(json.dumps(dict(note='Integral of sum(-2 Ti.Tj sij^(-eps)) times B4. No extra normalizations.',colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-2,3)),points=out),indent=1)+'\n')

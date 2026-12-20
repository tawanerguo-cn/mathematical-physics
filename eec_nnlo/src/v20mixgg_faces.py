"""Integrate the first two mixed GG Mellin poles on reduced faces."""
from v20mixgg import np,ROOT,WORK,subprocess,ct,lru_cache,json,soft_base
from v20pure import tree,mp
@lru_cache(None)
def lib():
    WORK.mkdir(exist_ok=True,parents=True)
    f=WORK/'v20mixgg_faces.dll'
    source=ROOT/'src/v20mixgg_faces.cpp'
    deps=[source,source.with_name('v20mixgg.cpp'),source.with_name('v20mixspin.hpp'),source.with_name('v20purespin.hpp')]
    if not f.exists()or f.stat().st_mtime<max(p.stat().st_mtime for p in deps):
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-fno-tree-vectorize','-fno-trapping-math',str(source),'-shared',
                        '-static-libgcc','-static-libstdc++','-o',str(f)],cwd=WORK,check=True)
    l=ct.CDLL(str(f))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    l.faces.argtypes=[ct.c_int,dp,dp,ct.c_double,ct.c_double]
    l.faces.restype=None
    return l

def pure(z):
    data=json.loads((ROOT/'results/v20purefour.json').read_text(encoding='utf8'))
    top=max(data['points'][str(z)]['estimates'],key=lambda q:q['config']['n'])
    return np.array(top['pairs'][1][2])

def faces(z,n,tiny=1e-36):
    x,g=np.polynomial.legendre.leggauss(n)
    x=(1+x)/2
    wr=g/2
    def unit(x):return np.sin(np.pi*x/2)**2
    def jac(x):return np.pi/2*np.sin(np.pi*x)
    r=np.ascontiguousarray(np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3))
    v=r[:,0].copy()
    # A repeated sine map smooths the logarithms at w=0,z and p=0,1.
    r[:,2]=unit(r[:,2])
    F=np.zeros(6)
    ranges=sorted(set([0,z/(1+z),min(.5,z),z]))
    for a,b in zip(ranges[:-1],ranges[1:]):
        r[:,0]=a+(b-a)*unit(unit(v))
        y=np.empty((len(r),6))
        lib().faces(len(r),r,y,z,tiny)
        F+=np.einsum('ijkp,i,j,k->p',y.reshape(n,n,n,6),wr*jac(x)*jac(unit(x))*(b-a),wr,wr*jac(x))
    return F
def evaluate(z,orders=(14,20,28)):
    g=pure(z)
    soft,base=soft_base(z)
    with mp.workdps(32):
        q=tree(mp.mpf(z),0,split=True)
        tree_pg=float(q[1]+q[2])
    data=dict(z=z,GF_k1_GG=g.tolist(),GA_k1_GG=base.tolist(),T_PG=tree_pg,orders=[])
    for n in orders:
        f=faces(z,n)
        s=[f[:2].sum(),2*g[2]+f[2:].sum()]
        total=(np.array(s)+soft[:2]).tolist()
        data['orders'].append(dict(n=n,faces=f.tolist(),gamma_i=s,total=total))
        print(z,n,f,total,tree_pg*2,flush=True)
    return data
if __name__=='__main__':
    import sys
    for z in map(float,sys.argv[1:]or ['.5']):
        data=evaluate(z)
        p=ROOT/'results'/f'v20mixgg_faces_{z}.json'
        p.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')

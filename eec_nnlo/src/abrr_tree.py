"""4D gamma* -> q1 qbar2 Q3 Qbar4 g5, current on line 12. Coupling-free spin sums."""
from pathlib import Path
from itertools import permutations,combinations
import numpy as np
from functools import lru_cache
import hashlib,ctypes,subprocess,tempfile,os,shlex,shutil,re
ROOT=Path(__file__).resolve().parents[1]
eta=np.array([1.,-1.,-1.,-1.])
tau=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
gamma=np.zeros((4,4,4),complex)
gamma[0]=np.diag([1.,1.,-1.,-1.])
gamma[1:,:2,2:]=tau
gamma[1:,2:,:2]=-tau
e=np.eye(4)
def dot(a,b):return np.sum(a*b*eta,axis=-1)
def sl(a):return np.einsum('i,ijk->jk',eta*a,gamma)
def spin(p):
    return np.sqrt(p[0])*np.vstack([np.eye(2),np.einsum('i,ijk->jk',p[1:]/p[0],tau)])
def bar(p):return spin(p).conj().T@gamma[0]
def basis(k):
    n=k[1:]/np.linalg.norm(k[1:])
    a=np.cross(e[1+np.argmin(abs(n)),1:],n)
    a/=np.linalg.norm(a)
    return np.array([np.r_[0,a],np.r_[0,np.cross(n,a)]])
def tree(p,photon=None,gluon=None,extra=False):
    p1,p2,p3,p4,k=p
    Q=sum(p)
    K=p3+p4
    L=K+k
    s,t=dot(K,K),dot(L,L)
    ext=[bar(p1),spin(p2),bar(p3),spin(p4)]
    a,b,c,d=ext
    j=c@gamma@d
    def prop(x):return sl(x)/dot(x,x)
    def join(A,B):return np.einsum('mij,mkl,m->ijkl',A,B,eta)
    def pol(A,r):return np.einsum('mij,m->ij',A,eta*r)
    def outer(A,B):return np.einsum('ij,kl->ijkl',A,B)
    def lines(f,h,gl):
        return a@(f@prop(p1+gl)@h+h@prop(-p2-gl)@f)@b
    if photon is None:photon=e[1:]
    if gluon is None:gluon=basis(k)
    vals=[]
    for u in photon:
        H=sl(u)
        J=lines(gamma,H,L)
        for v in gluon:
            V=sl(v)
            # gluon closer to q than the virtual link along the open line
            def porder(v1,l1,v2,l2):
                r,l=prop(p1+l1),prop(-p2-l2)
                z=a@(v1@r@v2@prop(p1+L)@H+v1@r@H@l@v2+H@prop(-p2-L)@v1@l@v2)@b
                return join(z,j)/s
            pL,pR=porder(V,k,gamma,K),porder(gamma,K,V,k)
            sL=join(J,c@V@prop(p3+k)@gamma@d)/t
            sR=join(J,c@gamma@prop(-p4-k)@V@d)/t
            T=(join(J,j)*dot(-L-K,v)+outer(pol(J,K-k),pol(j,v))+outer(pol(J,v),pol(j,k+L)))/(s*t)
            P=pL+pR
            S=sL+sR
            W=(pL-pR-sL+sR)/2+T
            vals.append([P,S,W,pL,pR,sL,sR,T] if extra else [P,S,W])
    return np.array(vals).reshape(len(photon),len(gluon),-1,2,2,2,2)
def sums(p):
    v=tree(p).transpose(2,0,1,3,4,5,6).reshape(3,-1)
    G=(v@v.conj().T).real
    P,S,W=G.diagonal()
    X=G[0,1]
    return dict(P=P,S=S,W=W,X=X,CF2f=P+S,CFCAf=W-(P+S)/4,CF2f_unsym=P+S+4*X,CFCAf_unsym=W-(P+S)/4-1.5*X)
def boost(x,K):
    m=np.sqrt(dot(K,K))
    a=np.sum(x[...,1:]*K[1:],axis=-1)
    return np.concatenate([((K[0]*x[...,0]+a)/m)[...,None],x[...,1:]+K[1:]*((x[...,0]+a/(m+K[0]))/m)[...,None]],axis=-1)
def event(rng):
    q=rng.random((5,4))
    z=2*q[:,0]-1
    t=np.sqrt(1-z*z)
    phi=2*np.pi*q[:,1]
    p=-np.log(q[:,2:3]*q[:,3:4])*np.stack([np.ones(5),t*np.cos(phi),t*np.sin(phi),z],axis=1)
    K=p.sum(axis=0)
    return boost(p,K*eta)/np.sqrt(dot(K,K))
def inv(p):
    return np.array([2*dot(a,b) for a,b in combinations(p,2)])
@lru_cache(None)
def eerad(backend="auto"):
    from amplitude_antenna import read_member
    raw=read_member('src/Zqq/treeZQ.f')
    assert hashlib.sha256(raw).hexdigest()=='6565207bb1591bf0067d130a8102a2d116e0dbe749ff99fa5b4394c123015b0c'
    source=raw.decode()
    functions=['A15432','A14352','B12354','B15234']
    bodies=''.join(re.search(r'^      function '+name+r'\(.*?^      end\s*$',source,re.S|re.M).group()+'\n' for name in functions)
    fc=shlex.split(os.environ.get('FC','gfortran'))
    if fc==['gfortran'] and not shutil.which(fc[0]):
        local=ROOT/'refs/reference/compiler.txt'
        if local.is_file():fc=shlex.split(local.read_text())
    if backend=='python' or (backend=='auto' and not shutil.which(fc[0])):
        # Fortran source is SHA256-pinned. Parse the arithmetic after joining
        # continuation columns, accepting only the simple scalar assignments.
        import ast
        def block(name):
            rows=re.search(r'^      function '+name+r'\(.*?^      end\s*$',bodies,re.S|re.M).group().splitlines()
            expr=[]
            for line in rows:
                if len(line)<7:continue
                if line[5]==' ':
                    if '=' in line:expr.append(line[6:].strip())
                else:expr[-1]+=line[6:].strip()
            txt='\n'.join(expr).replace('0d0','0.')
            tree=ast.parse(txt)
            for node in ast.walk(tree):
                if not isinstance(node,(ast.Module,ast.Assign,ast.Name,ast.Load,ast.Store,ast.BinOp,ast.UnaryOp,ast.USub,ast.UAdd,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow,ast.Constant)):
                    raise ValueError(type(node))
            code=compile(tree,'EERAD3 treeZQ.f','exec')
            def run(*args):
                env={f'y{i+1}{j+1}':v.value for (i,j),v in zip(combinations(range(5),2),args)}
                exec(code,{'__builtins__':{}},env)
                return env[name]
            return run
        return [block(n) for n in functions]
    with tempfile.TemporaryDirectory() as D:
        path=Path(D)/'tree.f'
        path.write_text(bodies)
        lib=Path(D)/'tree.so'
        subprocess.run([*fc,'-shared','-fPIC','-O1','-fdefault-real-8','-fdefault-double-8',str(path),'-o',str(lib)],check=True)
        mod=ctypes.CDLL(str(lib))
    procs=[]
    for nm in functions:
        fn=getattr(mod,nm.lower()+'_')
        fn.argtypes=[ctypes.POINTER(ctypes.c_double)]*10
        fn.restype=ctypes.c_double
        procs.append(fn)
    return procs
def probe(p,backend="auto"):
    args=list(map(ctypes.c_double,inv(p)))
    return np.array([f(*args) for f in eerad(backend)])
def compare(p):
    d=sums(p)
    B=probe(p)
    tt1=sum(sum(probe(p[list(o)])[:2]) for o in [(0,1,2,3,4),(1,0,2,3,4),(0,1,3,2,4),(1,0,3,2,4)])/4
    tt3=sum(B[2:])
    N=np.linalg.norm(tree(p))
    return d,dict(A=tt1,B=tt3,P=B[3],S=B[2],W=(tt1-tt3/2)/2,
                  photon=np.linalg.norm(tree(p,photon=[sum(p)]))/N,gluon=np.linalg.norm(tree(p,gluon=[p[4]]))/N)
if __name__=='__main__':
    p=event(np.random.default_rng(123))
    d,v=compare(p)
    print(d,v)
    print({k:d[k]/v[k] for k in 'PSW'})
    print(sums(p[[0,1,3,2,4]]))

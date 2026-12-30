import numpy as np
from pathlib import Path
from functools import lru_cache
import subprocess,ctypes as ct,json,os
from v20angpair_gen import root
folder=root/'build'/'v20ang'
lib=folder/('pair.dll' if os.name=='nt' else 'pair.so')
def build():
    folder.mkdir(exist_ok=True,parents=True)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-shared',('-static' if os.name=='nt' else '-fPIC'),'-Isrc','src/v20angpair.cpp','-o',str(lib)],cwd=root,check=True)
@lru_cache(None)
def kernel():
    if not lib.exists():build()
    return ct.CDLL(str(lib))
def single(p,e,t,c):
    en=np.ascontiguousarray(e,float);out=np.zeros((5,2))
    kernel().single(ct.c_int(p),ct.c_void_p(en.ctypes.data),ct.c_double(t),ct.c_double(c),ct.c_void_p(out.ctypes.data))
    return out
def expected(p,e,t,c):
    from v20angface import predict
    from v19forest import T
    from itertools import combinations
    e=np.array(e,dtype=T);t=T(t);c=T(c)
    # Move the auxiliary infinity point to finite coordinates by a translation and inversion.
    f=t+1-2*np.sqrt(t)*c
    Y=np.array([[0,0],[1,0],[0,0],[np.sqrt(t)*c,np.sqrt(t*(1-c*c))],[0,0]],dtype=T)
    Y[4]=Y[p]
    Y+=T('2.5')
    v=np.sum(Y*Y,axis=1);v[2]=1;Y[2]=0
    Y/=v[:,None]
    a=e*v;ord=[p,4]+[i for i in range(4)if i!=p]
    def q(x):return predict(a[ord],Y[ord],x)[-1,:5]
    D=np.sum((Y[:,None]-Y[None,:])**2,axis=2)*a[:,None]*a
    gate=lambda x:0 if x>=2 else 1 if x<=1 else (2-x)**2*(2*x-1)
    w=[D[i,j]*D[j,k]*D[i,k]for i,j,k in combinations(range(5),3)]
    z=[gate(max(w)/r) if r else 0 for r in w]
    rho=z[0]/sum(z)
    z=[gate(r/min(1,t,f))for r in [t,f,1]]
    pref=rho*z[0]/sum(z)*(3 if p==3 else 6)*np.prod(e)**2*t/(e[p]*e[4])
    ln=np.log(np.prod(e)**2*4*(1-c*c))-1
    d=T('1e-5')
    b=q(T(0));der=(q(d)-q(-d))/(2*d)
    return np.stack([pref*b,pref*(der+ln*b)],axis=1)
def compare():
    tests=[]
    for p in [0,1,3]:
        for e,t,c in [([.57,.98,.82,.48,.29],.38,-.26),([1,.23,.79,.14,.07],.011,.41)]:
            a=single(p,e,t,c);b=expected(p,e,t,c)
            print(p,t,a[:,0],b[:,0],a[:,1],b[:,1],flush=True)
            err=np.max(abs(a-b),axis=0)/np.max(abs(b),axis=0)
            tests.append(dict(p=p,e=e,t=t,c=c,a=a.tolist(),b=b.astype(float).tolist(),scaled=err.astype(float).tolist()))
    return tests
if __name__=='__main__':
    build();out=compare()
    (root/'results/v20angpair_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

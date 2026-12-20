"""Fixed-angle pair face by exact analytical energy root."""
from v20angpairq import np,ct,subprocess,os,folder,root,lru_cache,raw
from v20angpairaxis import project
import json
dll=folder/('pairroot'+('.dll' if os.name=='nt'else '.so'))
def build():
    src=(root/'src/v20angpairroot.cpp').read_text(encoding='utf-8-sig').replace('v20angpair.hpp',project(False))
    (folder/'v20angpairroot.cpp').write_text(src,encoding='utf8')
    subprocess.run(['g++','-std=c++17','-O3','-fno-tree-vectorize','-fno-math-errno','-shared',('-static' if os.name=='nt' else '-fPIC'),'-Isrc','build/v20ang/v20angpairroot.cpp','-o',str(dll)],cwd=root,check=True)
@lru_cache(None)
def kernel():
    if not dll.exists():build()
    return ct.CDLL(str(dll))
def fixed(p,E,t,c,z,orientation=1):
    if not 0<float(z)<1:raise ValueError("0<z<1")
    a=np.ascontiguousarray(np.stack([*E,t,c],axis=1),float)
    out=np.empty((len(a),5,2))
    kernel().angle(ct.c_int(len(a)),ct.c_int(p),ct.c_void_p(a.ctypes.data),ct.c_double(float(z)),ct.c_int(orientation),ct.c_void_p(out.ctypes.data))
    assert np.isfinite(out).all()
    return out
def check(p,e,t,c,orientation):
    # Compose the physical z of the original event with the inverse map and remove its Jacobian.
    e=np.asarray(e,float);q=np.arange(5);q[4]=p
    h=1+t-2*np.sqrt(t)*c
    D=np.array([[0,1,1,t],[1,0,1,h],[1,1,0,1],[t,h,1,0.]])[q[:,None],q]
    ref=raw(p,e[:,None],np.array([t]),np.array([c]))[0]
    recovered=np.zeros((5,2));err=0
    for s in range(4):
        for l in range(-1,4):
            if (s==3)!=(l==p):continue
            if not t and l not in (-1,0,3):continue
            keep=set(range(5))
            if s in (1,3):keep.remove(4)
            if s in (2,3):keep.remove(p)
            keep.discard(l)
            E=e*np.array([i in keep for i in range(5)],float)
            b=D@E;H=E@b/2
            for i in keep:
                for j in keep:
                    if (i<=j if orientation else i>=j)or D[i,j]==0:continue
                    z=D[i,j]*H/(b[i]*b[j])
                    if not 0<z<1:continue
                    a=np.array([*e,t,c,z],float);out=np.zeros(11)
                    kernel().checkroot(*(ct.c_int(u)for u in (1,p,s,l,i,j)),ct.c_void_p(a.ctypes.data),ct.c_void_p(out.ctypes.data))
                    err=max(err,abs(out[0]/e[i]-1))
                    recovered+=out[1:].reshape((5,2))*6*z*(1-z)**2*D[i,j]*e[i]/b[j]
    return dict(p=p,e=e.tolist(),t=t,c=c,orientation=orientation,energy_error=float(err),scaled_error=float(np.max(abs(recovered-ref))/(1+np.max(abs(ref)))),reference=ref.tolist(),recovered=recovered.tolist())
def checks():
    cases=[]
    for p in (1,0,3):
        for t,c in [(.42,-.2),(.03,.33),(0.,.53)]:
            for order in (0,1):cases.append(check(p,[1,.87,.52,.37,.31],t,c,order))
    return cases
if __name__=='__main__':
    data=checks()
    print(max(i['scaled_error']for i in data),max(i['energy_error']for i in data))
    (root/'results/v20angpairroot.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')

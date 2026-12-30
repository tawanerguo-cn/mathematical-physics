"""Seven-dimensional fixed-angle map for the residual strict 4D double difference."""
from v20np5 import root,folder,np,ct,subprocess,os,lru_cache,read
from itertools import combinations,permutations
lib=folder/('v20np5_bulk'+('.dll' if os.name=='nt' else '.so'))
def build():
    folder.mkdir(exist_ok=True,parents=True)
    headers=root/'build/v20ang'
    if not (headers/'exact.h').exists():
        from v20angbuild import header
        (folder/'exact.h').write_text(header(),encoding='utf8')
    check_weights(headers/'exact.h' if (headers/'exact.h').exists() else folder/'exact.h')
    if not (headers/'trijet.h').exists():
        from v20angtri_build import generate,names
        table=read('v9factor');data=[]
        for i,name in enumerate(names):
            tag,ch=name.split('_')
            for j,(a,b,_) in enumerate(generate(tag,ch,table[tag][ch])):
                for h,p in enumerate((a,b)):
                    for m,w in p.terms():
                        assert max(m)<24
                        data.append([j,i,h,*map(int,m),str(w.numerator)+'.L/'+str(w.denominator)])
        text=['static constexpr struct {int n,i,h,r,s,v,c;R d;} num[]={']
        text.extend('{'+','.join(map(str,t))+'},' for t in sorted(data))
        (folder/'trijet.h').write_text('\n'.join(text)+'};\n',encoding='utf8')
    src=(root/'src/v20angbulk.cpp').read_text(encoding='utf-8-sig')
    src=src.replace('static thread_local T num','static T num')
    (folder/'bulk5.h').write_text(src,encoding='utf8')
    q=src.split('void mult(')[0].replace('#include "exact.h"','using namespace rr;')
    q=q.replace('using R=long double;', 'using R=__float128;').replace('expl(', 'expq(')
    (folder/'bulkq.h').write_text(q,encoding='utf8')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
        '-fno-trapping-math','-shared','-static' if os.name=='nt' else '-fPIC',
        '-Ibuild/v20ang','-Ibuild/v20np5','-Isrc','src/v20np5_bulk.cpp','-lquadmath','-o',str(lib)],
        cwd=root,check=True)
@lru_cache(None)
def kernel():
    if not lib.exists():build()
    k=ct.CDLL(str(lib));k.np5_bulk.restype=k.bulk.restype=k.np5_info.restype=None
    return k

def check_weights(header):
    """Compare all five b^0 weights to the exact rational archive, orbit by orbit."""
    from v16group import blocks
    from v19forest import cols
    pair={};shapes={};mon={}
    for c,k,e,p in blocks(False):
        for m,w in p.terms():
            mi=mon.setdefault(tuple(map(int,m)),len(mon));di=shapes.setdefault(e,len(shapes))
            if k>2:continue
            row=pair.setdefault((mi,di),[0]*5)
            if not k and cols.index(c)<5:
                assert (48*w).denominator==1
                row[cols.index(c)]+=int(48*w)
    s=header.read_text(encoding='utf8')
    def data(name,n):
        t=s.split(' '+name+'[')[1].split('={')[1].split('};')[0]
        return np.fromstring(t,sep=',').reshape(-1,n)
    assert np.array_equal(data('pair5',2),list(pair))
    assert np.array_equal(np.rint(48*data('wt5',18)[:,0:15:3]),list(pair.values()))
    return len(pair)

def quality():
    a=np.empty(6)
    kernel().np5_info(ct.c_void_p(a.ctypes.data))
    return dict(zip(['events','orbits','promoted','sum_est','max_est','soft_quad'],a.tolist()))

def event(j,points,z=.5,rot=2,orientation=0,ext=3,which=-1,tol=1.e-8):
    """Each row stores energies[5], t, u, theta, phi, detector coordinate.
    For positive z the two detector energy slots are ignored for each pair."""
    points=np.ascontiguousarray(np.atleast_2d(points),float)
    if points.shape[1]!=10 or not 0<=j<3 or not (z==-1 or 0<z<1):raise ValueError('shape or chart')
    if not np.all(points[:,:7]>0) or not np.all((points[:,9]>0)&(points[:,9]<1)):raise ValueError('domain')
    if rot not in [1,2,4] or ext not in [0,1,2,3,4] or orientation not in [0,1] or not -1<=which<10 or tol<=0:raise ValueError('mode')
    out=np.empty((len(points),5,5))
    kernel().np5_bulk(len(points),j,ct.c_void_p(points.ctypes.data),ct.c_void_p(out.ctypes.data),
                      rot,orientation,ext,ct.c_double(z),which,ct.c_double(tol))
    if not np.all(np.isfinite(out)):raise ArithmeticError('nonfinite bulk')
    if ext>=3 and quality()['max_est']>tol:
        raise ArithmeticError('estimated tree cancellation exceeds requested local tolerance')
    return out

def cweight(j,points,rot=2,ext=1):
    x=np.ascontiguousarray(np.atleast_2d(points)[:,:9],float)
    if x.shape[1]!=9 or not 0<=j<3:raise ValueError('shape')
    out=np.empty((len(x),5,5))
    kernel().bulk(len(x),j,ct.c_void_p(x.ctypes.data),ct.c_void_p(out.ctypes.data),rot,0,ext,1)
    return out

def cube(j,nodes,z=.5,orientation=0,rot=2,ext=3,which=-1):
    """7D integrand summed over all spectator orders and detector labels, dt/t and du/u included."""
    r,s,t,u,a,theta,phi=np.asarray(nodes,float).T
    if not np.all((np.asarray(nodes)>0)&(np.asarray(nodes)<1)):raise ValueError('open cube')
    e=np.ones((len(r),5))
    out=np.zeros((len(r),5,5))
    for p,(i,k) in enumerate(combinations(range(5),2)):
        if which>=0 and which!=p:continue
        for A,B,C in permutations(sorted(set(range(5))-{i,k})):
            e[:,A]=1;e[:,B]=r;e[:,C]=r*s
            rows=np.c_[e,2*t*t,2*u*u,2*np.pi*theta,2*np.pi*phi,a]
            out+=event(j,rows,z,rot,orientation,ext,p)
    return out*(4/(r*s*t*u))[:,None,None]
if __name__=='__main__':build()

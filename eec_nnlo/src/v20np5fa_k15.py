"""Independent full-angle check of the new decomposition. Only K15 is sampled."""
from functools import lru_cache
import ctypes as ct,subprocess,time
import numpy as np
from scipy.stats import qmc
from v20np5fa_kernels import root,work,load,save
from v20np5fa_hard import charts
from v20np5fa_scan import groups
def code():
    b=(root/'src/v20np5fa_real.cpp').read_text(encoding='utf8')
    b=b.replace('int type=ch.type;','int type=ch.type;\n            if(ch.side)std::swap(l,r);')
    i=b.index('    E[i]=2*r/');j=b.index('    T U=1+E[i]',i)
    b=b[:i]+r'''
    E[i]=r/(1-r);
    E[j]=s/(1-s);
    if(ch.type){
        const int l=(i+(ch.side?1:4))%5,rr=(j+(ch.side?4:1))%5;
        const T D=std::max(h.a(j,l),h.a(j,rr));
        const T d=1-v[1]+v[1]*(1-r)*D;
        h.jac*=(1-s)/d;
        E[j]=s/d;
    }
''' +b[j:]
    i=b.index('    T ln=log(h.s(0,1))');j=b.index('    T amp;',i)
    b=b[:i]+'    T ln=0;\n'+b[j:]
    return b[:b.index('API void farecords')]+r'''
API void only15(double z,const Chart*chart,int nc,int n,const double*x,double*out,double tiny){
    for(int row=0;row<n;row++,x+=7){
        T ans=0,change[2]{};
        T coords[4]={T(x[0]),T(x[1]),T(x[2]),T(x[3])};
        Az a(0,x[5],x[6]);
        for(int j=0;j<nc;j++){
            const auto&c=chart[j];
            T sum=0;
            for(int f=c.active;;f=(f-1)&c.active){
                int flag=f|(15^c.active);
                T v[4];
                for(int k=0;k<4;k++)v[k]=flag>>k&1?x[k]:tiny;
                auto E=sample(z,c,v,x[4],a,0,nullptr,128+8192+64+16,flag);
                const T signed_value=__builtin_parity(unsigned(flag))?-E.val:E.val;
                sum+=signed_value;
                if((flag&12)==4||(flag&12)==8){
                    int l=(flag&12)==4?3:2;
                    int mask=15^(1<<l);
                    change[l-2]+=signed_value*cap(2048+4096,c,mask,coords,a)/c.rate[l];
                }
                if(!f)break;
            }
            ans+=sum;
        }
        out[3*row]=ans;out[3*row+1]=change[0];out[3*row+2]=change[1];
    }
}
}
'''
@lru_cache(None)
def engine(long=False):
    path=work/('v20np5fa_k15'+('_long'if long else '')+'.dll')
    src=path.with_suffix('.cpp')
    text=code()
    if not src.exists()or src.read_text(encoding='utf8')!=text or not path.exists()or any(f.stat().st_mtime>path.stat().st_mtime for f in (src,root/'src/v20np5fa_n4.hpp',root/'src/v20np5fa_spin.hpp')):
        src.write_text(text,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-shared','-Isrc',
                        *(['-DLONG']if long else []),str(src),'-o',str(path)],check=True,cwd=root)
    h=ct.CDLL(str(path))
    h.only15.restype=None
    V,D,I=ct.c_void_p,ct.c_double,ct.c_int
    h.only15.argtypes=[D,V,I,I,V,V,D]
    return h

def values(z,c,X,tiny=1e-30,long=False,split=False):
    c=np.ascontiguousarray(c,dtype=np.int32).reshape(-1,15)
    X=np.ascontiguousarray(X,dtype=np.float64).reshape(-1,7)
    out=np.empty((len(X),3))
    engine(long).only15(z,c.ctypes.data,len(c),len(X),X.ctypes.data,out.ctypes.data,tiny)
    return out if split else out[:,0]

def test_nodes():
    # Directly integrate the two selected variables using the new C++ code.
    from v20np5fa_bivariate import fibre
    from v20np5fa_curve import harmonic
    from mpmath import mp
    t,g=np.polynomial.legendre.leggauss(56)
    for name in ('base','separate'):
        c,z,raw=fibre(False,name)
        r,s,x,y,phi=map(float,raw)
        X=np.array([[r,s,x,y,(v+1)/2,.5+phi/(2*np.pi),(.5+u/2)%1]for u in t for v in t])
        Y=values(float(z),c,X)
        ref=float(load('period'+(''if name=='base'else '_separate'))['terms'][-1]['K15'].split()[0][1:])
        have=g@Y.reshape(len(t),len(t))@g/4
        print(name,'C++',have,'period',ref,flush=True)
        assert abs(ref-have)<2e-9

def block(z,n,seed,power=2.5):
    raw=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
    x=raw.copy();J=np.ones(len(x))
    for j in range(4):
        u=raw[:,j];r=u**power
        if j<2:
            v=1-u;F=r+v*v
            x[:,j]=r/F
            J*=v*(power*v/u+2)/F
        else:
            x[:,j]=r;J*=power/u
    Y=np.array([values(z,c,x,split=True)for c in groups(charts())])
    Y*=J[None,:,None]
    Y[:,:,1]*=raw[None,:,2]/power
    Y[:,:,2]*=raw[None,:,3]/power
    U=Y.sum(0)
    Y=Y.sum(2).T
    assert np.isfinite(Y).all()
    f=Y.sum(1)
    i=np.argmax(abs(f))
    return dict(seed=seed,power=power,means=Y.mean(0).tolist(),masks15_11_7=U.mean(0).tolist(),total=float(f.mean()),
            half=float(f[:len(f)//2].mean()),peak=float(f[i]/len(f)),point=raw[i].tolist())

def run(z,n,seed,reps):
    q=load('global_'+str(z))
    P=q['levels'][-1]['subtotal'][-1]
    rows=[]
    for j in range(reps):
        start=time.monotonic()
        label='k15cap_%s_%d_%d'%(z,n,seed+j)
        if (root/('results/v20np5fa_'+label+'.json')).exists():
            r=load(label)
        else:
            r=block(z,n,seed+j)
            save(label,r)
        rows.append(r)
        v=np.array([a['total']for a in rows])
        print(z,seed+j,'K15',round(v.mean(),3),'+-',round(v.std()/np.sqrt(max(1,j)),3),'LC',round(P+v.mean(),3),
              'peak',round(r['peak'],3),'seconds',round(time.monotonic()-start,2),flush=True)
    return rows
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:test_nodes()
    for j in sys.argv[1:]:
        z,n,seed,reps=j.split(',')
        run(float(z),int(n),int(seed),int(reps))

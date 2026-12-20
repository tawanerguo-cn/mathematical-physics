"""Replay only the two finite angular changes, splitting pair and triple faces."""
from v20np5fa_k15 import work,root,np,qmc,ct,subprocess,charts,lru_cache,code
from v20np5fa_kernels import save,load

def source():
    body=code()
    return body[:body.index('API void only15')]+r'''
API void onlycap(double z,const Chart*chart,int nc,int n,const double*x,double*out,double tiny){
    for(int row=0;row<n;row++,x+=9){
        T ans[3]{};
        Az a(0,x[5],x[6]);
        T coords[4]={T(x[0]),T(x[1]),T(x[2]),T(x[3])};
        for(int j=0;j<nc;j++){
            const auto&c=chart[j];
            for(int l=2;l<=3;l++){
                if(!(c.active&(1<<l)))continue;
                int mask=15^(1<<l);
                const T multiplier=x[l+5]*cap(2048+4096,c,mask,coords,a)/c.rate[l];
                if(multiplier==0)continue;
                bool triple=c.type?(l==3&&c.type!=2):(c.split==(l==2?2:1));
                bool shift=triple&&(c.type==3||c.type==5);
                int F=c.active&3;
                for(int k=F;;k=(k-1)&F){
                    int flag=k|((15^F)&mask);
                    T v[4];
                    for(int h=0;h<4;h++)v[h]=flag>>h&1?x[h]:tiny;
                    T signed_weight=__builtin_parity(unsigned(flag))?-multiplier:multiplier;
                    T val=sample(z,c,v,x[4],a,0,nullptr,128+8192+64+16,flag).val;
                    ans[int(triple)]+=signed_weight*val;
                    if(triple){
                        if(shift&&(flag&2)){
                            T D=(C(1)+a.a*sqrt(v[2])).sq();
                            T L=D*(1-v[1])+v[1];
                            v[1]/=L;
                            val=sample(z,c,v,x[4],a,0,nullptr,128+8192+64+16,flag).val*D/L;
                        }
                        ans[2]+=signed_weight*val;
                    }
                    if(!k)break;
                }
            }
        }
        for(int l=0;l<3;l++)out[3*row+l]=ans[l];
    }
}
}
'''
@lru_cache(None)
def engine():
    path=work/'v20np5fa_capcheck.dll'
    src=path.with_suffix('.cpp');u=source()
    if not src.exists()or src.read_text(encoding='utf8')!=u or not path.exists()or any(p.stat().st_mtime>path.stat().st_mtime for p in (src,root/'src/v20np5fa_spin.hpp',root/'src/v20np5fa_n4.hpp')):
        src.write_text(u,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-shared','-Isrc',
                        str(src),'-o',str(path)],check=True,cwd=root)
    h=ct.CDLL(str(path))
    V,D,I=ct.c_void_p,ct.c_double,ct.c_int
    h.onlycap.argtypes=[D,V,I,I,V,V,D]
    h.onlycap.restype=None
    return h
def replay(z,n,seed,power=2.5):
    raw=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
    x=np.column_stack((raw,raw[:,2:4]/power))
    J=np.ones(len(x))
    for j in range(4):
        u=raw[:,j];v=u**power
        if j<2:
            h=1-u;D=v+h*h
            x[:,j]=v/D;J*=h*(power*h/u+2)/D
        else:
            x[:,j]=v;J*=power/u
    d=charts()
    out=np.empty((len(x),3))
    engine().onlycap(z,d.ctypes.data,len(d),len(x),x.ctypes.data,out.ctypes.data,1e-30)
    ans=(J[:,None]*out).mean(0)
    if n==11:
        f=load('k15cap_%s_%d_%d'%(z,n,seed))
        assert abs(sum(f['masks15_11_7'][1:])-ans[:2].sum())<1e-7
    return ans

def run():
    pts={}
    for z,seed in ((.25,86510),(.5,86410),(.75,86610)):
        v=np.array([replay(z,11,seed+j)for j in range(5)])
        w=np.column_stack((v,v[:,1]-v[:,2]))
        mu=w.mean(0);err=w.std(0,ddof=1)/2
        print(z,mu,'se',err,flush=True)
        pts[str(z)]=dict(seed=seed,n=11,rows=w.tolist(),mean=mu.tolist(),sampling_se=err.tolist())
    save('capcheck',dict(columns=['pair','triple','triple_after_sigma','boundary'],points=pts))
if __name__=='__main__':run()

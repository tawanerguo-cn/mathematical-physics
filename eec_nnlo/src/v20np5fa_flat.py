"""A soft radial parametrization independent of the two angular directions."""
from v20np5fa_real import root,work,ct,cells,np,subprocess,lru_cache
from v20np5fa_scan import groups
def code():
    t=(root/'src/v20np5fa_real.cpp').read_text(encoding='utf8')
    i=t.index('    E[i]=2*r/');j=t.index('    if(mode&8)',i)
    t=t[:i]+r'''
    auto radial=[&](int u,T v){
        T w=(h.p[u].sq()+h.q[u].sq())/2,d=1-v+v*w;
        h.jac*=((1-v)*(1+v)+v*v*w)/d;
        return v/((1-v)*d);
    };
    E[i]=radial(i,r);
    E[j]=radial(j,s);
    '''+t[j:]
    return t.replace('int flag=f|(15^mask);',r'''
                int flag=f|(15^mask);
                if((mode&262144)&&(flag&1)){
                    if(!f)break;
                    continue;
                }''')
@lru_cache(None)
def engine(long=False):
    path=work/('v20np5fa_flat'+('_long' if long else '')+'.dll')
    fn=path.with_suffix('.cpp');work.mkdir(parents=True,exist_ok=True)
    text=code()
    if not fn.exists()or fn.read_text(encoding='utf8')!=text or not path.exists()or any(p.stat().st_mtime>path.stat().st_mtime for p in [fn,root/'src/v20np5fa_n4.hpp',root/'src/v20np5fa_spin.hpp']):
        fn.write_text(text,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-shared','-O3','-march=native','-fno-math-errno','-Isrc',
                        *(['-DLONG']if long else []),str(fn),'-o',str(path)],cwd=root,check=True)
    h=ct.CDLL(str(path))
    D,V,I=ct.c_double,ct.c_void_p,ct.c_int
    h.fasum.argtypes=[D,V,I,I,V,V,D,D,D,I,I]
    h.fasum.restype=None
    return h
def evaluate(z,d,x,power,mode,long=False,tiny=1e-30):
    d=np.ascontiguousarray(d,np.int32);x=np.ascontiguousarray(x,np.float64)
    y=np.empty((len(x),16,5))
    engine(long).fasum(z,d.ctypes.data,len(d),len(x),x.ctypes.data,y.ctypes.data,tiny,power,0,mode,1)
    return y
def density(z,X,modes,beta=(1,3,3),power=2.5,long=False,tiny=1e-30):
    ans=[];u=X[:,4]
    for m,(d,mode,b) in enumerate(zip(groups(cells(True,False)),modes,beta)):
        d=d[(d[:,5]==0)|(d[:,6]==0)]
        x=X.copy()
        if m==2:
            v=u**b;w=(1-u)**b
            x[:,4]=v/(v+w)
            jac=b*(u*(1-u))**(b-1)/(v+w)**2
        else:
            x[:,4]=1-u**b
            jac=b*u**(b-1)
        x[:,4]=np.clip(x[:,4],np.nextafter(0.,1.),np.nextafter(1.,0.))
        ans.append(evaluate(z,d,x,power,mode,long,tiny)*jac[:,None,None])
    return np.array(ans)
def run(z,n,first,count,tag='flat',power=2.5,beta=(1,3,3)):
    from v20np5fa_bulk import modes,scan
    extra=8192+131072
    return scan(z,n,first,count,tag=tag,mode=[i+extra for i in modes()],power=power,beta=beta)
if __name__=='__main__':
    import sys
    for a in sys.argv[1:]:
        z,*args=a.split(',')
        run(float(z),*map(int,args))

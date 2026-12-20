"""Independent angular atlas. Always put the harder unmeasured leg on the left."""
from v20np5fa_real import root,work,ct,cells,np,subprocess,lru_cache
from v20np5fa_scan import groups
def code():
    t=(root/'src/v20np5fa_real.cpp').read_text(encoding='utf8')
    t=t.replace('int type=ch.type;','int type=ch.type;\n            if(ch.side)std::swap(l,r);')
    # Variables s,r in the target function are now ordered so that i is always
    # the hard one. The value of s is already multiplied by r.
    i=t.index('    E[i]=2*r/');j=t.index('    T U=1+E[i]',i)
    t=t[:i]+r'''
    int l=ch.type?((ch.side?j:i)+4)%5:(i+(ch.side&1?1:4))%5;
    int rr=ch.type?((ch.side?i:j)+1)%5:(j+(ch.side&2?1:4))%5;
    if(ch.type&&ch.side)std::swap(l,rr);
    const T ell=-log1p(-z);
    auto ref=[&](int u,int p)->T{
        if(!(mode&2))return 1;
        if((mode&32)&&(u==0||u==4))return 1;
        if(p==m)return expm1(t*ell);
        if(p==n)return expm1((1-t)*ell);
        return 1;
    };
    auto map=[&](int u)->T{
        T D=h.p[u].sq()+h.q[u].sq(),scale=1;
        if(mode&8){
            T c=(D-h.a(u,k))/((1-z)*D);
            scale/=1-c/(1+c*c);
        }
        if(ch.type){
            T a=h.a(u,rr),b=h.a(u,l);
            if(mode&65536){a*=a;b*=b;}
            scale*=(a*ref(u,l)+b*ref(u,rr))/(a+b);
        }else scale*=ref(u,u==i?l:rr);
        return 2*scale/D;
    };
    const T fi=map(i),fj=map(j);
    E[i]=r*fi/(1-r);
    E[j]=s*fj/(1-s);
    if(mode&32768){
        if(ch.type){
            T alpha=ref(j,ch.type==1||ch.type==4?l:rr);
            T d=1-v[1]+v[1]*(1-r)*alpha/fj;
            E[j]=s*alpha/d;
            h.jac*=(1-s)/d;
        }else{
            auto apply=[&](int p,T q,T A,T B){
                T v=1-q,g=v*A+q*B;
                E[p]=q*g/v;
                h.jac*=(v*v*A+q*(2-q)*B)/g;
            };
            apply(i,r,ref(i,l),fi);
            apply(j,s,ref(j,rr),fj);
        }
    }
    '''+t[j:]
    return t
@lru_cache(None)
def engine(long=False):
    path=work/('v20np5fa_order'+('_long' if long else '')+'.dll')
    fn=path.with_suffix('.cpp');work.mkdir(parents=True,exist_ok=True)
    text=code()
    if not fn.exists()or fn.read_text(encoding='utf8')!=text or not path.exists() or any(p.stat().st_mtime>path.stat().st_mtime for p in [fn,root/'src/v20np5fa_n4.hpp',root/'src/v20np5fa_spin.hpp']):
        fn.write_text(text,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-shared','-O3','-march=native','-fno-math-errno','-Isrc',
                        *(['-DLONG']if long else []),str(fn),'-o',str(path)],cwd=root,check=True)
    h=ct.CDLL(str(path))
    D,V,I=ct.c_double,ct.c_void_p,ct.c_int
    h.fasum.argtypes=[D,V,I,I,V,V,D,D,D,I,I]
    h.farecords.argtypes=[D,V,I,V,V,D,I]
    h.fasum.restype=h.farecords.restype=None
    return h
@lru_cache(None)
def charts():
    d=cells(True,False)
    d=d[(d[:,5]==0)|(d[:,6]==0)]
    out=[]
    for c in d:
        if not c[7]:out.append(c);continue
        # Keep the rates and active flags of the reflected order. The
        # involution 0<->4,1<->3 leaves both quark endpoints unchanged as a set.
        from v20np5fa_real import chart
        m,n,k,i,j,t,h,en,s,ref=c[:10]
        v=np.array(chart(4-m,4-n,4-k,4-j,4-i,t,0,0,0,ref),np.int32)
        v[:10]=m,n,k,j,i,t,1,0,0,ref
        out.append(v)
    return np.ascontiguousarray(out,np.int32)
def evaluate(z,d,x,power,mode,long=False,tiny=1e-30):
    d=np.ascontiguousarray(d,np.int32);x=np.ascontiguousarray(x,np.float64)
    out=np.empty((len(x),16,5))
    engine(long).fasum(z,d.ctypes.data,len(d),len(x),x.ctypes.data,out.ctypes.data,tiny,power,0,mode,1)
    return out
def density(z,X,modes,beta=(1,3,3),power=2.5,long=False,tiny=1e-30):
    ans=[];u=X[:,4]
    for m,(d,mode,b) in enumerate(zip(groups(charts()),modes,beta)):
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
def run(z,n,first,count,tag='order',smooth=True,squared=False,power=2.5,beta=(1,3,3)):
    from v20np5fa_bulk import modes,scan
    extra=8192+16384+32768*int(smooth)+65536*int(squared)
    return scan(z,n,first,count,tag=tag,mode=[i+extra for i in modes()],power=power,beta=beta)
if __name__=='__main__':
    import sys
    for a in sys.argv[1:]:
        z,*args=a.split(',')
        run(float(z),*map(int,args))

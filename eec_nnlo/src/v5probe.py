"""Nine logit projections with the same h=1 in each cut. C++ code generation for D4."""
import sys,subprocess,json,time
import numpy as np
from multiprocessing import Pool
from pathlib import Path
root=Path(__file__).resolve().parents[1]
work=root/'build/v5d4'
R=root/'results'
z=np.array([float(t) for t in (root/'data/nine_z.txt').read_text().split()])
def project(t):
    v=(np.array(t)[:,None]-np.log(z/(1-z)))**2
    return np.exp(-v/2)*(v*v-10*v+15)/(8*np.sqrt(2*np.pi)*z*(1-z))
def angular(j):
    from amplitude_qqg import stripped
    u=j*.125
    x=1/(1+np.exp(-np.longdouble(u)))
    return [u,float(x*(1-x)*stripped(x,nmax=76,channel='D',unsafe_endpoint=True))]
def g3(workers):
    with Pool(workers) as p:
        t=np.array(p.map(angular,range(-104,105)))
    def fun(k):return .125*k*t[::k,1]@project(t[::k,0])
    x=dict(nodes=t.tolist(),h1=fun(1).tolist(),h1_coarse=fun(2).tolist(),h1_coarsest=fun(4).tolist())
    print(x['h1'],fun(1)-fun(2))
    (R/'v5probe3.json').write_text(json.dumps(x,indent=1)+'\n')
def generate():
    p=(root/'src/v5d4_moment.cpp').read_text()
    p=p[:p.index('T obs(')]+r'''
using Nine=std::array<T,9>;
Nine obs(T a,T b,T c,T d,T e,T f,int power){
 T x=a+b+c,y=a+d+e,t=b+d+f,v=c+e+f;
 Nine o={};
 auto weight=[&](T u,T h,T k){
    if(!u||u>=h*k)return;
    T r=logl(u/(h*k-u));
    if(fabsl(r)>16)return;
    static const Nine zs={.01L,.05L,.1L,.25L,.5L,.75L,.9L,.95L,.99L};
    static const Nine l=[](){Nine g;for(int i=0;i<9;i++)g[i]=logl(zs[i]/(1-zs[i]));return g;}();
    for(int i=0;i<9;i++){
        T y=sq(r-l[i]);
        o[i]+=h*k/2*expl(-y/2)*(y*y-10*y+15)/(8*sqrtl(2*pi)*zs[i]*(1-zs[i]));
    }
 };
 weight(a,x,y);weight(b,x,t);weight(c,x,v);weight(d,y,t);weight(e,y,v);weight(f,t,v);
 return o;
}
using Block=std::array<Nine,2>;
Block solve''' + p.split('Vec solve')[1]
    p=p.replace('Vec sum','Block sum').replace('T m=obs','Nine m=obs').replace('T z4=obs','Nine z4=obs')
    p=p.replace('*m;',';').replace('T KA=0,KB=0;', 'Nine KA={},KB={};').replace('KA+=','for(int i=0;i<9;i++)KA[i]+=').replace('KB+=','for(int i=0;i<9;i++)KB[i]+=').replace('*z4;','*z4[i];')
    for i,c in enumerate('AB'):
        p=p.replace(f'sum[{i}]+=fac*(K{c}/az-S{c});',f'for(int j=0;j<9;++j)sum[{i}][j]+=fac*(K{c}[j]/az-S{c}*m[j]);')
    p=p[:p.index(' printf(')]+' for(auto w:R)for(auto val:w)printf(" %.18Lg",val);puts("");\n}\n'
    (work/'probe.cpp').write_text(p)
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-DEXTENDED','-Ibuild/v5d4','-Isrc','build/v5d4/probe.cpp','-o','build/v5d4/probe'],cwd=root,check=True)
def task(job):
    n,az,d,f=job;t=time.time()
    u=np.fromstring(subprocess.check_output([work/'probe',str(n),str(az),str(d),'0','.5',str(f)]),sep=' ').reshape(2,-1)
    print(job,round(time.time()-t,2),u[:,4],u.sum(0),flush=True)
    return dict(job=job,rows=u.tolist())
def g4(workers):
    generate()
    rows=[]
    with Pool(workers) as p:
        for v in p.imap_unordered(task,[(n,a,d,f) for n,a,d,f in [(12,12,-2,0),(14,14,-3,0),(16,18,-2,0),(18,18,-3,0),(20,18,-2,0),(24,18,-3,1),(28,20,-3,1)]]):
            rows.append(v);(R/'v5probe4.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':
    {'g3':g3,'g4':g4}[sys.argv[1]](int(sys.argv[2]))

"""Scrambled finite RV in the three-jet color D with common smooth weights."""
from v5probe import *
from scipy.stats import qmc
import ctypes as ct
def build():
    generate()
    p=(work/'probe.cpp').read_text()
    p=p.split('Block solve')[0].replace('std::array<T,9>','std::array<T,12>').replace('    T r=logl(u/(h*k-u));','''    T z=u/(h*k);
    o[9]+=u*(1-z);o[10]+=u*(1-z)*z;o[11]+=u*(1-z)*z*z;
    T r=logl(u/(h*k-u));''')+'''
struct S{T x,y,w;};
S get(T x,int k){
  T y=1-x;
  if(k==1)return {x,y,1};
  if(k==3)return {x*x,y*(1+x),2*x};
  if(k==2)return {x*x*(1+2*y),y*y*(1+2*x),6*x*y};
  T u=x*sqrtl(x),v=y*sqrtl(y);
  return {u/(u+v),v/(u+v),1.5L*sqrtl(x*y)/sq(u+v)};
}
extern "C" void sample(int N,double*points,double*values,int power){
 for(int j=0;j<N;++j,points+=5,values+=24){
   auto k=get(points[0],power),x=get(points[1],power),t=get(points[2],power),r=get(points[3],power);
   T y=pi*points[4]/4,a0=cosl(y),b0=sinl(y);
   T angles[4]={a0,-a0,b0,-b0};T az=4;
   Block sum={};
   '''+'T U=k.x'+p.split('T U=k.x')[1].split('   }\n }\n return sum;')[0].replace('for(auto t:G)for(auto r:G){','').replace('i<9','i<12').replace('j<9','j<12')+'''
   for(int a=0;a<2;a++)for(int b=0;b<12;b++)values[12*a+b]=sum[a][b];
 }
}'''
    (work/'rq.cpp').write_text(p)
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-DEXTENDED','-shared','-fPIC','-Ibuild/v5d4','-Isrc','build/v5d4/rq.cpp','-o','build/v5d4/rqnew.so'],cwd=root,check=True)
def calc(args):
    seed,power,k=args
    x=qmc.Sobol(5,seed=seed).random_base2(power)
    y=np.zeros((len(x),24))
    fc=ct.CDLL(str(work/'rqnew.so')).sample
    fc(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),k)
    if not np.isfinite(y).all():
        raise ArithmeticError((seed,power,k,x[np.where(~np.isfinite(y))[0][:2]]))
    return dict(seed=seed,power=power,k=k,mean=y.mean(0).tolist(),peak=(abs(y).max(0)/len(x)).tolist())
def run(power,n,workers,k,seed):
    name='v5rq_%d_%d'%(k,power)
    st=time.monotonic()
    with Pool(workers) as p, (root/'data'/(name+'.jsonl')).open('w') as f:
        vals=[]
        for a in p.imap(calc,[(seed+j,power,k) for j in range(n)]):
            print(json.dumps(a),file=f,flush=True)
            vals.append(np.array(a['mean']).reshape(2,12).sum(0))
            print(len(vals),round(time.monotonic()-st,1),np.round(np.mean(vals,0),3),np.round(np.std(vals,0)/max(1,len(vals)-1)**.5,3),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='build':build()
    else:run(*map(int,sys.argv[1:]))

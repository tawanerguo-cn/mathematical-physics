from v6angle import *
from itertools import product
def cases():
    for i,k in product([0,1],[2,3]): yield i,4,k,5-k,1-i
    for j,l in product([2,3],[0,1]):
        yield 4,j,5-j,l,1-l
        yield 5-j,j,4,l,1-l
def mapped(v):
    s=np.zeros((5,5));s[np.tril_indices(5,-1)]=v;s=s+s.T
    for i,j,k,l,r in cases():
        Y=s[i,j]+s[j,k]+s[i,k]
        u,v,w=s[i,j]/Y,s[j,k]/Y,s[i,k]/Y
        b=v/(u+v)
        d=(1+4*b*(1-b)*u*v/w)**.5
        a=.5*(1+d+v*(1+d-2*b)/(u+w))
        c=.5*(1-d+u*(1-d-2*b)/(v+w))
        low=(1-a)*s[i,l]+(1-b)*s[j,l]+(1-c)*s[k,l]
        yield low,low/(Y+s[i,l]+s[j,l]+s[k,l]),(i,j,k,l)
def inspect():
    for t in json.loads((base/'results/v6peak.json').read_text()):
        for e in t['events']:
            print(t['seed'],[(float(y),float(g),order) for y,g,order in sorted(mapped(e['s']))[:2]])
if __name__=='__main__':inspect()

def buildmis(so="mis.so"):
    if not (work/'anglebase.hpp').exists():build()
    header=(base/'src/v6ab.cpp').read_text().split('struct Gg {')[1].split('static constexpr Gg gc')[0]
    header=('struct Gg {'+header).replace('Real','double').replace('int i,j,k,l;', 'int i,j,k,l,r;')
    header=header.replace('static constexpr double low=1.e-6;', 'static constexpr double low=1.e-6, top=.01;')
    header=header.replace('Step{0,l,1}', 'Step{0,i<2?l:i,1}').replace('sqrt(low+(1-low)*x[3]*x[3]*x[3])','sqrt(low*pow(top/low,x[3]))')
    header=header.replace('for(int r:{l,1-i})','int spec=r;for(int r:{l,spec})').replace('if(gamma<=low)','if(gamma<=low||gamma>=top)').replace('density(f,2,1-i)','density(f,2,spec)')
    header=header.replace('double x=cbrt((gamma-low)/(1-low));','').replace('den*=2*sqrt(gamma)/(3*(1-low)*x*x);','den*=2/(sqrt(gamma)*log(top/low));')
    header+='static constexpr Gg gc[]={' + ','.join('{'+','.join(map(str,t))+'}' for t in cases())+'};\n'
    header+='''
static double mappedPdf(const Inv &s){
 double v=0;for(auto&g:gc)v+=g.density(s);
 return v/12.;
}
static double mixSample(event &p,Inv &s,double*x){
 const double a=.6;
 if(x[0]<a)channels[int(x[0]*channels.size()/a)].sample(p,x);
 else gc[min(11,int(12*(x[0]-a)/(1-a)))].emit(p,x);
 return s.fill(p);
}
extern "C" void pdfcheck(int n,double*x,double*y){
 for(int j=0;j<n;j++,x+=9,y+=6){
  event p;Inv s;double m=mixSample(p,s,x);
  if(m<1.e-12)continue;
  double q=pdf(s),r=mappedPdf(s),v=.6*q+.4*r;
  y[0]=1/v;y[1]=q/v-(x[0]<.6?1/.6:0.);y[2]=r/v-(x[0]>=.6?1/.4:0.);
  V a={};for(auto t:p){a=a+t;y[3]=max(y[3],abs(t.e*t.e-t.norm2()));}
  y[4]=sqrt(a.norm2())+abs(1-a.e);
  if(x[0]>.6) {
   auto&g=gc[min(11,int(30*(x[0]-.6)))];
   y[5]=g.density(s)==0;
  }
 }
}
'''
    s=(base/'src/v6angle.cpp').read_text()
    s=s.replace('#include "v6fallback.hpp"','#include "v6fallback.hpp"\n'+header)
    s=s.replace('channels[int(x[0]*channels.size())].sample(p,x);','').replace('Inv s;double m=s.fill(p);','Inv s;double m=mixSample(p,s,x);')
    s=s.replace('double b=1./pdf(s);','double b=1./(.6*pdf(s)+.4*mappedPdf(s));')
    (work/'mis.cpp').write_text(s)
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-fPIC','-shared','-I.', '-I'+str(base/'src'),'mis.cpp',str(base/'build/v5d5/kernel.o'),'-l:libgfortran.so.5','-o',so],check=True,cwd=work)

def test(p,seed,so):
    x=qmc.Sobol(9,seed=seed).random_base2(p)
    fn=ct.CDLL(str(work/so)).pdfcheck
    y=np.zeros((len(x),6))
    fn(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data))
    assert np.isfinite(y).all()
    return [*y[:,:3].mean(0),*y[:,3:].max(0)]
if __name__=='__main__' and ('run' in sys.argv or 'test' in sys.argv):
    import v6angle as v
    so='mis.so' if 'run' in sys.argv else 'mischeck.so'
    buildmis(so)
    y=np.array([test(15,73272+i,so) for i in range(16)])
    (base/'results/v6mis_check.json').write_text(json.dumps(dict(means=y.mean(0)[:3].tolist(),se=(y.std(0)/15**.5)[:3].tolist(),max=y.max(0)[3:].tolist(),raw=y.tolist()),indent=2)+'\n')
    print('density audit',y.mean(0),y.std(0)/15**.5,y.max(0)[3:],flush=True)
    if 'run' not in sys.argv:sys.exit()
    v.mode='mis';run('data/v6mis.jsonl',18,15,1e-6,2.5e-5,7,67431)
    show('data/v6mis.jsonl')

"""Independent positive four-dimensional quadrature of the weighted parallel scalar."""
from v20jetdbl_quad import pref,grid,root
from v20rfdbl import save,load
from functools import lru_cache
import mpmath as m
import subprocess,time,sys

exe=root/'build/v20rfdbl_quad.exe'
def compile_quad():
    subprocess.run(['g++','-O3','-std=c++17','-o',str(exe),str(root/'src/v20rfdbl_quad.cpp')],check=True)

def hyper(b,kind):
    if kind<2:a,d,c=3-2*b,2+kind+4*b,5+kind+6*b
    else:a,d,c=-4-6*b,b,2*b
    k=c-a-d
    G=m.gamma
    def emit(a,d,c,h):
        for i in range(66):
            yield h
            h*=((a+i)*(d+i))/((c+i)*(i+1))
    yield from emit(a,d,c,1)
    yield from emit(a,d,1-k,G(c)*G(k)/G(c-a)/G(c-d))
    yield from emit(c-a,c-d,1+k,G(c)*G(-k)/G(a)/G(d))

@lru_cache(None)
def data():
    m.mp.dps=65
    h=m.mpf('1e-5')
    xs=[j*h for j in range(-6,7)if j]
    V=m.matrix([[x**j for j in range(12)]for x in xs])**(-1)
    def coeffs(values):
        return [m.nstr(m.fdot(list(V[j,:]),values),26)for j in range(5)]
    lines=[]
    for mode in (0,1,2):
        for j,cp in enumerate(zip(*(hyper(x,mode)for x in xs))):
            row=coeffs([a*x for a,x in zip(cp,xs)])
            if mode==2 or j<66:assert abs(m.mpf(row[0]))<m.mpf('1e-25')
            lines.extend(row)
    lines.extend(coeffs([pref(x)for x in xs])[:4])
    return ' '.join(lines)+'\n'

def run(n,t=(4,0,-4,-3),tag='parallel'):
    payload=data()+''.join(grid(n,j)for j in t)
    a=time.perf_counter()
    q=subprocess.run([str(exe),tag],input=payload,text=True,capture_output=True,check=True)
    w=q.stdout.split();assert len(w)==4 and all(m.isfinite(m.mpf(j))for j in w)
    ref=load(1,tag)['numeric'][-3:]
    errors=[float(abs(m.mpf(x)-m.mpf(y)))for x,y in zip(w,ref)]
    print(n,w[:3],errors,round(time.perf_counter()-a,3),flush=True)
    return dict(n=n,transforms=t,b2S=w[:3],absolute=errors)

if __name__=='__main__':
    compile_quad()
    samples=[]
    tag='sumtop'if 'sumtop'in sys.argv else 'parallel'
    for n in list(map(int,[a for a in sys.argv[1:]if a!='sumtop']))or [12,20,32]:
        samples.append(run(n,tag=tag))
        save(1,tag+'_numeric',samples)



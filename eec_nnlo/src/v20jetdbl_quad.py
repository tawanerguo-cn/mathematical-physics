"""Prepare the two Gauss-function Taylor jets and tensor-product quadrature."""
import mpmath as m
import json,subprocess,time
from functools import lru_cache
from pathlib import Path
from scipy.special import roots_legendre
root=Path(__file__).resolve().parents[1]
exe=root/'build/v20jetdbl_quad.exe'
def compile():
    subprocess.run(['g++','-O3','-std=c++17','-o',str(exe),str(root/'src/v20jetdbl_quad.cpp')],check=True)
def hyper(b,kind):
    if kind==0:a,d,c=3-2*b,2+4*b,5+6*b
    else:a,d,c=-3-6*b,b,2*b
    k=c-a-d
    G=m.gamma
    def emit(a,d,c,h):
        for i in range(66):
            yield h
            h*=((a+i)*(d+i))/((c+i)*(i+1))
    yield from emit(a,d,c,1)
    yield from emit(a,d,1-k,G(c)*G(k)/G(c-a)/G(c-d))
    yield from emit(c-a,c-d,1+k,G(c)*G(-k)/G(a)/G(d))
def pref(b):
    return 8*m.exp(-3*m.euler*b)*m.gamma(3-2*b)*m.gamma(1+b)*m.beta(2+4*b,3+2*b)/((1+b)*m.gamma(1+2*b))
@lru_cache(None)
def data():
    m.mp.dps=65
    h=m.mpf('1e-5')
    xs=[j*h for j in range(-6,7)if j]
    V=m.matrix([[x**j for j in range(12)]for x in xs])**(-1)
    def coeffs(values):
        return [m.nstr(m.fdot(list(V[j,:]),values),26)for j in range(5)]
    lines=[]
    for mode in [0,1]:
        for j,cp in enumerate(zip(*(hyper(x,mode)for x in xs))):
            row=coeffs([a*x for a,x in zip(cp,xs)])
            if mode==1 or j<66:assert abs(m.mpf(row[0]))<m.mpf('1e-25')
            lines.extend(row)
    lines.extend(coeffs([pref(x)for x in xs])[:4])
    return ' '.join(lines)+'\n'
def grid(n,t):
    # Polynomial endpoint flattening, independent transformations in the four variables.
    z,w=roots_legendre(n);u=(z+1)/2
    if t==0:x,d=u,1
    elif t>0:x,d=u**t,t*u**(t-1)
    elif t==-2:x,d=u*u*(3-2*u),6*u*(1-u)
    elif t==-3:x,d=u**3*(10-15*u+6*u**2),30*u**2*(1-u)**2
    elif t==-4:x,d=u**4*(5-4*u),20*u**3*(1-u)
    return str(n)+'\n'+'\n'.join(f'{a:.19g} {b:.19g}'for a,b in zip(x,d*w/2))+'\n'
def run(n,t=(4,0,-4,-3)):
    payload=data()+''.join(grid(i,j)for i,j in zip(n,t))
    a=time.perf_counter()
    q=subprocess.run([str(exe)],input=payload,text=True,capture_output=True,check=True)
    w=q.stdout.split();assert len(w)==4 and all(m.isfinite(m.mpf(j))for j in w)
    print(n,t,w,round(time.perf_counter()-a,3),flush=True)
    return dict(n=n,transforms=t,b2S=w)
if __name__=='__main__':
    compile();V=[]
    for n in [12,18,24,32,42,54,68]:
        V.append(run((n,n,n,n)))
        if n in [32,54]:V.append(run((n,n,n,n),(3,0,-3,-2)))
        (root/'results/v20jetdbl_parallel_numeric.json').write_text(json.dumps(V,indent=1)+'\n',encoding='utf8')

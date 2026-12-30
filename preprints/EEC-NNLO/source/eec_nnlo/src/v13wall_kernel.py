"""Compile AP angular averages from exact v9cone_split polynomials."""
from functools import cache
from collections import defaultdict
from v9cone_split import parent,root
import numpy as np
import subprocess,ctypes
from math import prod
from v12ang import cols
# y and r=K-y denote the last two azimuth-dependent pair masses.
# The angular denominators are y,r,y+m,r+n. Store moments by recursion.
def generate():
    lines=[]
    def add(expr):
        v='g'+str(len(lines))
        lines.append('const R '+v+'='+expr+';')
        return v
    @cache
    def moment(i,j,E):
        if i and 12 in E:
            return moment(i-1,j,without(E,12))
        if j and 20 in E:
            return moment(i,j-1,without(E,20))
        if len(set(E))>1:
            p,q=sorted(set(E))[:2]
            if p==15 and q==20:p,q=q,p
            A=moment(i,j,without(E,q))
            B=moment(i,j,without(E,p))
            if (p,q) in ((12,15),(20,23)):
                return add(f'({A}-{B})/'+('m' if p==12 else 'n'))
            c={(12,20):'K',(12,23):'(K+n)',(20,15):'(K+m)',(15,23):'(K+m+n)'}[p,q]
            return add(f'({A}+{B})/{c}')
        if not E:
            assert i+j<=3
            if not i+j:return '1'
            a='*'.join(['Y']*i+['Z']*j)
            return add(a+{(2,0):'+d',(0,2):'+d',(1,1):'-d',(3,0):'+3*Y*d',
                      (0,3):'+3*Z*d',(2,1):'+(Z-2*Y)*d',(1,2):'+(Y-2*Z)*d'}.get((i,j),''))
        u=E[0]
        if i+j:
            a,b=(i-1,j) if i else (i,j-1)
            l=moment(a,b,E[1:])
            p=moment(a,b,E)
            if (i>0)==(u in (12,15)):
                return add(f'{l}-'+('m' if u==15 else 'n')+f'*{p}')
            return add({12:'K',20:'K',15:'(K+m)',23:'(K+n)'}[u]+f'*{p}-{l}')
        assert len(E)<=2
        return f'r{u}_{len(E)}'
    def without(E,a):
        q=list(E);q.remove(a);return tuple(q)
    @cache
    def scalar(p):
        return add('*'.join(t for t,i in zip(['H','U','V','C'],p)for _ in range(i)) or '1')
    @cache
    def denom(E):
        return add('1/('+'*'.join({7:'H',11:'U',19:'V',24:'C',27:'(U+V+C)',28:'(K+C)'}[u] for u in E)+')') if E else '1'
    # x appears only through X=x(1-x). Reduce it exactly before generating C++.
    for col,tab in parent().items():
        rows=defaultdict(list)
        for E,p in tab.items():
            az=tuple(a for a in E if a in (12,20,15,23))
            den=denom(tuple(a for a in E if a not in az))
            groups=defaultdict(lambda:[0]*5)
            for e,q in (1536*p.subs({7:0})).terms():
                assert q.q==1
                groups[e[1:7]][e[0]]=int(q.p)
            mon=defaultdict(list)
            for (h,u,v,i,j,c),(p0,p1,p2,p3,p4) in groups.items():
                assert p3==-2*p4 and p2==p4-p1
                term=scalar((h,u,v,c))+'*'+moment(i,j,az)
                mon[p0,p1,p4].append(term)
            for coeff,ss in mon.items():
                rows[coeff].append(den+'*('+'+'.join(ss)+')')
        terms=[]
        for (a,b,c),ss in rows.items():
            terms.append(f'({a}+X*({b}+X*({c})))*('+'+'.join(ss)+')')
        lines.append(f'out[{cols.index(col)}]=('+'+'.join(terms)+')/1536;')
    return '''
#include <cmath>
using R=long double;
extern "C" void kernel(int N, const R *p,R *out){
 for (int i=0;i<N;++i,p+=10,out+=6){
 const R X=p[0],H=p[1],U=p[2],V=p[3],C=p[4],Y=p[5],Z=p[6],d=p[7]/2,
         k=p[8],l=p[9],K=Y+Z,m=H+U,n=H+V;
 const R r12_1=1/k,r20_1=1/l,r12_2=Y/(k*k*k),r20_2=Z/(l*l*l);
 const R a=sqrtl(k*k+m*(2*Y+m)),b=sqrtl(l*l+n*(2*Z+n));
 const R r15_1=1/a,r23_1=1/b,r15_2=(Y+m)/(a*a*a),r23_2=(Z+n)/(b*b*b);
'''+'\n'.join(lines)+'\n}}\n'
@cache
def build():
    src=generate()
    path=root/'build/v13wall.cpp'
    so=path.with_suffix('.so')
    path.parent.mkdir(exist_ok=True)
    if not path.exists() or path.read_text()!=src or not so.exists():
        path.write_text(src)
        subprocess.run(['g++','-fPIC','-O2','-shared',str(path),'-o',str(so)],check=True)
    k=ctypes.CDLL(str(so)).kernel
    k.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];k.restype=None
    return k
def kernel(*args):
    p=np.ascontiguousarray(np.stack(np.broadcast_arrays(*args),axis=-1),dtype=np.longdouble)
    q=np.zeros((*p.shape[:-1],6),dtype=p.dtype)
    build()(p.size//10,p.ctypes.data,q.ctypes.data)
    return q
if __name__=='__main__': print(build())

"""Quadruple precision replay with exactly the same Sobol realizations as v5rq.py."""
from v5rq import *
import re
def buildquad():
    import sympy as s
    c=(root/'src/v5d4.hpp').read_text()
    c=c[c.index('#include "tree.inc"'):]+(work/'rq.cpp').read_text().split('#include "v5d4.hpp"')[1]
    c=c.replace('#include "tree.inc"',(work/'tree.inc').read_text()).replace('#include "uc12.inc"',(work/'uc12.inc').read_text())
    lp='0'
    for j in reversed(range(1,21)):
        coef=s.bernoulli(2*j)/s.factorial(2*j+1)
        lp='('+str(s.N(coef,44))+'Q+h*'+lp+')'
    c=c[:c.index('  return t*(1-t/4')]+ '  return t*(1-t/4+h*'+lp+');\n}\n'+c[c.index('inline T li(T'):]
    c=re.sub(r'(\d|\.)L\b',r'\1Q',c)
    for name in ['log1p','log','exp','fabs','sqrt','cos','sin','pow']:c=c.replace(name+'l(',name+'q(')
    c=c.replace('extern "C" void sample(','extern "C" void samplequad(')
    c='#include <quadmath.h>\n#include <array>\nusing T=__float128;constexpr T pi=M_PIq; inline T sq(T x){return x*x;}\n'+c
    (work/'quadprobe.cpp').write_text(c)
    subprocess.run(['g++','-DLEGACY5','-O3','-std=gnu++17','-march=native','-shared','-fPIC','build/v5d4/quadprobe.cpp','-lquadmath','-o','build/v5d4/old128.so'],cwd=root,check=True)
    subprocess.run(['g++','-O3','-std=gnu++17','-march=native','-shared','-fPIC','build/v5d4/quadprobe.cpp','-lquadmath','-o','build/v5d4/rq128.so'],cwd=root,check=True)
def recalc(args):
    seed,power,k=args
    x=qmc.Sobol(5,seed=seed).random_base2(power)
    # w=t*(1-r), f=U*w. Re-evaluate the regions with the smallest relative f.
    y=x*x*(3-2*x) if k==2 else x*x
    w=y[:,2]*(1-y[:,3])
    keep=(w<3e-6)|(y[:,0]<2e-6)|(1-y[:,0]<5e-8)|(1-y[:,1]<1e-7)
    x=x[keep].copy()
    z=np.zeros((2,len(x),24))
    for i,(so,fn) in enumerate([('rqnew.so','sample'),('rq128.so','samplequad')]):
        fun=getattr(ct.CDLL(str(work/so)),fn)
        fun(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(z[i].ctypes.data),k)
    assert np.isfinite(z).all()
    return dict(seed=seed,k=k,power=power,Nreplay=len(x),avg=(z.sum(1)/len(w)).tolist(),peak=(abs(z).max(axis=1)/len(w)).tolist())
if __name__=='__main__':
    if sys.argv[1]=='build':buildquad()
    else:
        k,power,n,workers,seed=map(int,sys.argv[1:])
        with Pool(workers) as P,open(root/'data'/('v5quad_fixed_%d_%d.jsonl'%(k,power)),'w') as file:
            for l in P.imap(recalc,[(seed+i,power,k) for i in range(n)]):
                print(json.dumps(l),file=file,flush=True);print(l['seed'],l['Nreplay'],np.array(l['avg'])[:,[16,21]],flush=True)

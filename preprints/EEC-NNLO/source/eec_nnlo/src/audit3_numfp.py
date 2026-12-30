"""Numerical check of finite parts from cached angular nodes, with analytic logarithmic subtractions."""
import numpy as np
import sympy as s
from scipy.special import roots_legendre
from audit3_lp import D,L,read
import json,math
def kernel(z,name,pmax):
    val=np.zeros_like(z)
    integ=np.zeros(2)
    data=read('loc3_end')
    for i,x in enumerate([z,1-z]):
        for p in range(-1,pmax+1):
            q=s.Poly(s.sympify(data[str(i)][name].get(str(2*p),'0')),L)
            for (k,),c in q.terms():
                val+=float(c)*x**p*np.log(x)**k
                def f(r):return (-1.)**k*math.factorial(k)/(r+1.)**(k+1) if r!=-1 else 0.
                integ+=float(c)*np.array([f(p),f(p+1) if not i else f(p)-f(p+1)])
    return val,integ
def run():
    exact=read('audit3_fp')
    out=[]
    for n in [84,140,216]:
        d=read('audit3_gl%d'%n)
        z=np.array(d['z'])
        w=roots_legendre(n)[1]/2
        for name in ['D3','F0']:
            a=np.array(d['d'])[:,d['columns'].index(name)]
            truth=np.array([float(exact[str(i)][name]['decimal']) for i in (0,1)])
            for p in [-1,0,1]:
                h,I=kernel(z,name,p)
                y=(w*(a-h))@np.column_stack([np.ones(n),z])+I
                print(n,name,p,y,y-truth,flush=True)
                out.append(dict(n=n,name=name,through=p,observed=y.tolist(),error=(y-truth).tolist()))
    (D/'audit3_numfp.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()

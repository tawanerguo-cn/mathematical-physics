"""Direct C moment of the three- and four-body FFA/FFF projection inputs."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
from scipy.special import roots_legendre
import numpy as np
import json,time,sys
ROOT=Path(__file__).resolve().parents[1]
BUILD=ROOT/'build/v20cmmix'
def save(name,d):
    f=ROOT/'results'/(name+'.json')
    f.write_text(json.dumps(d,indent=1,allow_nan=False)+'\n',encoding='utf8')
def read(name='v20cmmix'):
    return json.loads((ROOT/'results'/(name+'.json')).read_text(encoding='utf8'))
def simplex(n,power=6):
    g,w=roots_legendre(n)
    t=(1+g.astype(np.longdouble))/2
    x=t**power;w=power*x/t*w/2
    x,y=np.broadcast_arrays(x[:,None],x[None,:])
    den=1+x+x*y
    jac=(w[:,None]*w[None,:])*x/den**3
    for H,A,B in permutations([1/den,x/den,x*y/den]):
        yield H,A,B,6*H*(2*H+A*A+B*B)*jac/((A+B)*(H+B)*(H+A))
def L(k,n=48):
    out=np.zeros(5,dtype=np.longdouble)
    for H,A,B,wt in simplex(n):
        h=np.log(A*B)+(k-1)*np.log(H)
        for j in range(5):
            out[j]+=wt.sum();wt=wt*h/(j+1)
    return out.astype(float)
def G(k):
    return np.array(read()['GF'][k])
def GlA(k):
    return np.array(read()['GA'][k])
def three():
    return dict(L=[L(k).tolist()for k in range(3)],L15=L(1.5).tolist())
if __name__=='__main__':
    d=three()
    print(d)
    if not (ROOT/'results/v20cmmix.json').exists():save('v20cmmix',d)

"""All 52 products in vector-singlet RR, global soft mapping. Finite analytic coefficients."""
from poly_rr3 import *
from singlet_born import numerator
from singlet_eik_wick import ip
from collections import Counter
from functools import reduce
import operator
def prod(x):return reduce(operator.mul,x,1)
# masks for 12,34,15,25,35,45. Their powers ensure a Hall matching.
masks=[3,3,12,12,17,18,20,24]
def matching(d,p):
    if not d:return []
    for i,a in enumerate(p):
        if (a&d[0])==a:
            w=matching(d[1:],p[:i]+p[i+1:])
            if w is not None:return [a]+w
    return None

@lru_cache(None)
def dot(i,j):
    return sum((a*b for a,b in zip(ip(i,j),ctx(5).gens()) if a),ctx(5).constant(0))
def mass2(i):return dot(i,i)/2
@lru_cache(None)
def termsS():
    data=json.loads((ROOT/'results/singlet_eik_wick.json').read_text())
    out={}
    for sign,m,sig,d in data['diagrams']:
        den=tuple(sorted(d,key=int.bit_count))
        assert matching(den,masks) is not None
        p=ctx(5).constant(0)
        for c,w in data['kernels'][','.join(map(str,sig))]:
            p+=sign*c*prod(dot(m[i],m[j]) for i,j in w)
        out[den]=out.get(den,0)+p*F(1,8*64)
    assert len(data['diagrams'])==52
    return out

def five(N,L,J,soft=True):
    # U_L = W_L(12)^2 W_L(34)^2 W_L(15) W_L(25) W_L(35) W_L(45)
    p=ctx(5).constant(0)
    prop={k:gfun(mass2(k),J) for d in termsS() for k in d if k not in masks}
    for d,w in termsS().items():
        rem=masks.copy()
        for k in d:
            if k in rem:rem.remove(k)
            else:w=w*prop[k]
        p+=w*prod(mass2(k) for k in rem)
    p*=prod(gfun(mass2(k),L) for k in masks)
    if soft:
        x=sum(mass2(k) for k in masks[-4:])
        p*=x*gfun(x,N)
    return p

def four(L,J):
    # G_s D log s / 8, companion of the RR soft subtraction
    a,b,c,d,e,f=ctx(4).gens()
    def h(b,c,d,e):
        return numerator(a,b,c,d,e,f)*gfun(b+c+f,J)*gfun(a+b+d,J)
    p=h(b,c,d,e)-h(d,e,b,c)-h(c,b,e,d)+h(e,d,c,b)
    p*=a*f*gfun(a,L)**2*gfun(f,L)**2
    def log(x):return -sum(F(1,j)*(1-x)**j for j in range(1,J+1))
    return p*(log(b)-log(c)-log(d)+log(e))/8
def softcoeff(N):
    return sum(F(1,j) for j in range(4,N+4))
def angles(P,n):
    cases={'same':(0,1,2),'cross':(0,2,4)}
    if n==5:cases['qg']=(0,4,4)
    return {k:dump(transform(reduce_pair(P,n,i,j)*w,n)) for k,(i,j,w) in cases.items()}
def generate(N,L,J):
    start=time.time()
    data={'N':N,'L':L,'J':J,'convention':'Born normalized, kappa removed, global mapping. Finite regulators only.'}
    for key,n,p in (('soft',4,four(L,J)*softcoeff(N)),('real',5,five(N,L,J))):
        print(key,'monomials',len(p),time.time()-start,flush=True)
        data[key]=angles(p,n)
        print(key,[len(x) for x in data[key].values()],time.time()-start,flush=True)
    data['point']={}
    mp.dps=55
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        y={key+':'+k:evaluate(read(v),z) for key in ['real','soft'] for k,v in data[key].items()}
        data['point'][z]={k:mp.nstr(x,25) for k,x in y.items()}
        if z=='0.5':print(data['point'][z])
    (ROOT/('results/srr3_%d%d%d.json'%(N,L,J))).write_text(json.dumps(data)+'\n')
if __name__=='__main__':generate(*map(int,sys.argv[1:]))

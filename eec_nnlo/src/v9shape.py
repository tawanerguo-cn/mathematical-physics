"""Conditional triple splitting at fixed light-cone fractions."""
from v9factor import *
from math import comb
from itertools import permutations
h=1-e
def params(p,d):
    d=d.subs({2:1,3:1,4:1})/9
    n=max(sum(k[2:5]) for k,w in p.terms())//3
    assert all(sum(k[2:5])==3*n for k,w in p.terms())
    return n,d
def permute(p,i):
    t=list((x,y,z));t[2],t[i]=t[i],t[2] # swap edge i and c corresponds to swap 0 and 2-i
    return p.compose(*T.gens()[:5],t[0],t[1],*T.gens()[7:])
def expand(p,d,fold=False):
    n,r=params(p,d)
    f=defaultdict(dict)
    for k,w in p.terms():
        a0=tuple(j-n for j in k[2:5])
        f[a0][(0,)*5+k[5:]]=w
    P=defaultdict(lambda:O)
    for g,t in f.items():
        poly=T.from_dict(t)
        i=g.index(max(g));u0=list(g);u0[2],u0[i]=u0[i],u0[2]
        if fold:
            if i!=2:
                assert permute(r,2-i)==r
                poly=permute(poly,2-i)
            i=2
        for j in range(u0[2]+1):
            for k in range(u0[2]-j+1):
                P[i,u0[0]+j,u0[1]+k]+=poly*((-1)**(j+k)*comb(u0[2],j)*comb(u0[2]-j,k))
    return {k:w for k,w in P.items() if w},r
def load():
    return {name+'_'+k:tuple(map(read,row)) for name,w in json.loads((root/'results/v9factor.json').read_text()).items() for k,row in w.items()}
if __name__=='__main__':
    for key,(p,d) in load().items():
        t,r=expand(p,d,True)
        for (i,j,k),w in sorted(t.items()):
            g=w.gcd(r)
            print(key,j,k,len(w/g),str((r/g).factor()))

def red(n,d):
    if not n:return O,I
    g=n.gcd(d);return n/g,d/g
def add(a,b):
    p,d=a;q,w=b;g=w.gcd(d);u=w/g;v=d/g
    return red(p*u+q*v,d*u)
def rf(i,j,l):
    def gamma(v,n):
        return prod((v+k for k in range(n)),start=I),prod((v-k for k in range(1,1-n)),start=I)
    p1,d1=gamma(h,i);p2,d2=gamma(h,j);p3,d3=gamma(2*h,i+j)
    p4,d4=gamma(h,l)
    return p1*p2*d3*d4,d1*d2*p3*p4
def average(p,d,fold=False):
    tab,r=expand(p,d,fold)
    A=[(O,I)]*4
    for (i,j,k),w in tab.items():
        b0=[0,1,2];b0[i],b0[2]=b0[2],b0[i]
        # a = 1 - z, b = 1 - y, c = 1 - x as direction norms
        fs=[z,y,x]
        L=1-fs[b0[0]];M=1-fs[b0[1]];R=fs[b0[0]]*fs[b0[1]]
        if j<0 and k<0:
            assert j==k==-1
            n1,d1=rf(j,k,0)
            A[i]=add(A[i],(w*n1,r*d1*L*M))
            continue
        for l in range(max(j,k,0)+1):
            n1,d1=rf(j,k,l)
            co=prod((v-j)*(v-k) for v in range(l))//__import__('math').factorial(l)
            n1*=co*w*R**l*L**max(0,j-l)*M**max(0,k-l)
            d1*=r*L**max(0,l-j)*M**max(0,l-k)
            A[3]=add(A[3],(n1,d1))
    return A
def folding():
    out={}
    for key,(p,d) in load().items():
        f=average(p,d,True)
        g=average(p,d)
        for i in (2,3):
            n,r=f[i]
            print(key,i,len(n),r.factor(),flush=True)
        out[key]=dict(full=[[str(a),str(b)] for a,b in g],folded=[[str(a),str(b)] for a,b in f[2:]])
    return out
if __name__=='__main__':
    (root/'results/v9shape.json').write_text(json.dumps(folding(),indent=1)+'\n')

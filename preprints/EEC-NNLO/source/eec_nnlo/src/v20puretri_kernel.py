"""Obtain the labelled Abelian qgg splitting function from the pure photon-like trace."""
from functools import lru_cache
from collections import defaultdict
from math import prod
import abel5
import v9triple as tc


def raw():
    # q, qbar, g, g, g -> q, g, g, qbar, g
    perm=(0,3,1,2,4)
    def relabel(v):
        return sum(1<<perm[k] for k in range(5)if v>>k&1)
    X=[tc.C.gen(tc.edge(perm[i],perm[j])) for i,j in tc.edges]
    @lru_cache(None)
    def dot(i,j):
        return sum((n*h for n,h in zip(abel5.dots(i,j),X) if n),tc.C.constant(0))
    data=defaultdict(lambda:tc.C.constant(0))
    T=abel5.by_dimension(4)
    for i,j,sign,mult,name,v in abel5.load()[0]:
        E=tuple(sorted(relabel(d) for d in v[1:4]+v[5:]))
        if sum(d<=7 for d in E)<2:continue
        num=sum(c*prod(dot(v[a],v[b])for a,b in w)for c,w in T[name])
        data['FFF',0,E]+=num*(sign*mult)/256
    return data


def derive():
    p,d=tc.clear(tc.factor(tc.extract(raw())['FFF']))
    g=p.gcd(d)
    p,d=p/g,d/g
    return p,d


def verify():
    from v9triple import H,J,K,x,y,z,a,b,c
    p,d=derive()
    h=2*H*(H+J+K)+J**2+K**2
    n=x*(1+x*x)+a*(x*(x+y)+(1-y)**3)+b*(x*(x+z)+(1-z)**3)-y*z*(a*a+b*b)
    args=list(tc.T.gens())
    args[4]=1-a-b
    assert 2*p.compose(*args)==h*n
    assert d.compose(*args)==a*b*y*z*J*K
    return True


if __name__=='__main__':
    print(verify())

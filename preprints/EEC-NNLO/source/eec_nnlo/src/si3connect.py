"""Finite dlog system for radial endpoint GPLs, no fitted constants."""
from si3radial import *
from collections import Counter
from functools import lru_cache
from math import prod
factors=[p,p-1,z*p-1,z*p*p-2*z*p+1,z*p*p-2*p+1,z*p*p-(z+1)*p+z,z*z*p*p-(z+1)*p+1]
names=[str(g.p) for g in factors]
def powers(h):
    return {names.index(str(f)):int(k) for f,k in h.factor()[1] if f.degrees()[0]}
@lru_cache(None)
def df(i,j):
    if i==j:return {}
    d=c[i]-c[j]
    return sub(powers(d.p),powers(d.q))
def deriv(w,s):
    D=[]
    t=(1,)+w+(0,)
    for i,a in enumerate(w):
        for k,n in sub(df(a,t[i]),df(a,t[i+2])).items():
            D.extend(((v,s),k,n*q) for v,q in reg(w[:i]+w[i+1:]).items())
    for i,a in enumerate(s):
        for k,n in {'p':[(0,1)],'q':[(1,1),(2,-1)],'m':[(0,1),(1,1),(2,-1)],'c':[]}[a]:
            D.append(((w,s[:i]+s[i+1:]),k,n))
    out=Counter()
    for v,k,n in D:out[v,k]+=n
    return [(v,k,n) for (v,k),n in out.items() if n]
def fmp(h):
    return R.from_dict({(a,0,b)+(0,)*8:fmpq(i,j) for i,j,a,b in h})
def main():
    data=json.loads((ROOT/'results/si3radial.json').read_text())['words']
    S={(tuple(w),s) for w,s,g in data}
    T={}
    while S:
        a=S.pop()
        T[a]=deriv(*a)
        S.update(v for v,k,n in T[a] if v not in T)
    W=sorted(T,key=lambda h:(len(h[0])+len(h[1]),h))
    I={a:i for i,a in enumerate(W)}
    mats=[[(I[v],k,int(n.numerator),int(n.denominator)) for v,k,n in T[a]] for a in W]
    assert all(j<i for i,row in enumerate(mats) for j,*_ in row)
    co=[]
    for w,s,(a,b) in data:
        d=powers(fmp(b))
        co.append([I[tuple(w),s]]+[d.get(i,0) for i in range(len(factors))])
    h=dict(factors=names,basis=W,connection=mats,coeff_order_poles=co)
    print(len(W),sum(map(len,mats)),Counter(len(w)+len(s) for w,s in W))
    print(names)
    (ROOT/'results/si3connect.json').write_text(json.dumps(h,separators=(',',':'))+'\n')
if __name__=='__main__':main()

"""Hermite reduction against a moving GPL vector for the Bqq energy t."""
from v20sing_bfiber import *
from functools import lru_cache
from math import comb
def scaledadd(a,b,c):
    for k,v in b.items():add(a,k,(v*c).reduce())
def endpoint_rules(links):
    @lru_cache(None)
    def germ(h,a,n):
        # tau f'/f, tau=t-a.
        f=parse(h).num
        d=degree(f)
        if not d:return Rat(0)
        if h==('t - 1' if a else 't'):return Rat(int(n==0))
        if n==0:return Rat(0)
        r=[Rat(polycoeff(f,j))for j in range(d+1)]
        if a:r=[sum(r[i]*comb(i,j)for i in range(j,d+1))for j in range(d+1)]
        return (((n*r[n]) if n<=d else Rat(0))-sum(
            germ(h,a,n-i)*r[i]for i in range(1,min(d,n)+1))).__truediv__(r[0]).reduce()
    @lru_cache(None)
    def at(a,k,n,w=0):
        if n==0 and w==0:return {('b',a,k):Rat(1)}
        if w>weight(k):return {}
        out={}
        for j,h,c in links[k]:
            if not n:
                if h==('t - 1' if a else 't'):
                    scaledadd(out,at(a,j,0,w-1),Rat(c)/w)
                continue
            for d in range(n+1):
                g=germ(h,a,d)
                if g:scaledadd(out,at(a,j,n-d,w),g*c/n)
        if n:scaledadd(out,at(a,k,n,w+1),Rat(-w-1)/n)
        return reduce(out)
    return at
@lru_cache(None)
def elementary(h,n):
    if h is None:return False
    return degree(parse(h).num)==2 or n==1
@lru_cache(None)
def hermite(h,n):
    if h is None:return t**(n+1)/(n+1)
    return (form(h,n-1)/(1-n)).reduce()
@lru_cache(None)
def lower(h,n,g):
    P=hermite(h,n)
    f=parse(g).num
    if not degree(f):return []
    return list(pieces((-P*Rat(f.derivative(0),f)).reduce()))

def reduce_t(idx):
    A=read_parts(idx)
    links=connectionX(idx,A)
    at=endpoint_rules(links)
    todo=defaultdict(dict)
    for i,row in A.items():
        for p,n,c in row:add(todo[i],(p,n),c)
    output={}
    for i in sorted(links,key=weight,reverse=True):
        for (h,n),b in todo[i].items():
            if not b:continue
            if elementary(h,n):
                add(output,('U',h,n,i),b)
                continue
            P=hermite(h,n)
            for a in (0,1):
                if h==('t - 1'if a else 't'):
                    scaledadd(output,at(a,i,n-1),b*(2*a-1)/(1-n))
                else:
                    r=(at_t(P.num,Rat(a))/at_t(P.den,Rat(a))).reduce()
                    if r:scaledadd(output,at(a,i,0),b*r*(2*a-1))
            for j,g,w in links[i]:
                for f,m,c in lower(h,n,g):add(todo[j],(f,m),(b*c*w).reduce())
    return reduce(output),links
def read_t(idx):
    def decode(h):
        b,w=h[-1]
        return tuple(h[:-1])+((b,tuple(w)),)
    return {decode(k):unpack(a,d) for k,a,d in load('bt'+str(idx))}
if __name__=='__main__':
    for idx in range(2):
        st=time.perf_counter()
        YD,links=reduce_t(idx)
        print(idx,'reduced',len(YD),len(links),time.perf_counter()-st,flush=True)
        print('counts',Counter((k[0],k[1],k[2]if len(k)>3 else 0)for k in YD))
        for k,p in YD.items():
            if k[0]=='U' and degree(parse(k[1]).num)>1:print(k,len(p.num),len(p.den))
        save('bt'+str(idx),[[k,*write_term(c)] for k,c in YD.items()])

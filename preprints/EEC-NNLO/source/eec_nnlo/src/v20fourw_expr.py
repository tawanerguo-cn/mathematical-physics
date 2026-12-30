"""Factor the marked angular masters into rational prefactors and
elementary weight <= 2 functions. t,k,z are rational energy variables."""
from v20four_gpl import Rat,Q,ring,t,k,z,X,Y,x,y,g,m,Z,J,v,q,description,substitute,trunc,masters,split,degree,variable,root_t,b
from v20four_words import lead,at0
from v20four_reduction import lift
from v20fourw_masters import Marks
from v20fourw_reduce import load,root,basis
from collections import defaultdict,Counter
from functools import lru_cache
from math import prod
import time,gzip,json
O=(0,(),())
class Poly:
    def __init__(self,d):
        if isinstance(d,dict):self.d={k:lift(v) for k,v in d.items()if v}
        elif isinstance(d,Poly):self.d=d.d
        else:self.d={O:lift(d)}if d else {}
    def rat(self):
        assert len(self.d)<=1 and (not self.d or O in self.d)
        return self.d.get(O,Rat(0))
    def __neg__(self):return Poly({k:-u for k,u in self.d.items()})
    def __add__(self,w):
        a=self.d.copy()
        for k,t in Poly(w).d.items():
            if k in a:a[k]+=t
            else:a[k]=t
        return Poly(a)
    __radd__=__add__
    def __sub__(self,w):return self+(-w)
    def __rsub__(self,w):return -self+w
    def __mul__(self,w):
        ans={}
        for (i,l,d),a in self.d.items():
            for (j,h,e),r in Poly(w).d.items():
                if i+j>2:continue
                k=(i+j,tuple(sorted(l+h)),d+e)
                if k in ans:ans[k]+=a*r
                else:ans[k]=a*r
        return Poly(ans)
    __rmul__=__mul__
    def __truediv__(self,w):
        r=Poly(w).rat()
        return Poly({k:v/r for k,v in self.d.items()})
    def __rtruediv__(self,w):return Poly(w)/self
    def __pow__(self,n):return prod([self]*n,start=Poly(1))
    def red(self):return Poly({k:v.reduce()for k,v in self.d.items()})
args={}
def arg(v):
    r=Poly(v).rat().reduce()
    key=description(r);args[key]=r
    return key
def log(v):
    r=arg(v)
    assert r!='0'
    return Poly({(0,(r,),()):1})if r not in ('1','-1')else Poly(0)
def li(v):
    r=arg(v)
    return Poly({(0,(),(r,)):1})if r!='0'else Poly(0)
B=Poly({(1,(),()):Rat(1)})
def phase(v):
    l=log(v)
    return 1+B*l+(B**2)*(l*l)/2
def raw4(i):
    a,L,lis=masters(False)[i]
    if i==0:return Poly(1)
    scale=Poly((a/J).reduce())
    arg0=(L/v).reduce()
    if i==7:
        H=log((1/q).reduce())
        return scale*(B*H+B**2*(2*H-li(lis[0])+li(lis[1])))
    F=(1+2*B)*phase(arg0)
    if i>=3:F=F/2
    return scale*(F+B**2*sum(li(r)for r in lis))

@lru_cache(None)
def functions():
    raw=list(map(raw4,range(8)))
    M=Marks(Poly(x),Poly(y),Poly(g),Poly(t),Poly(q*t),B,log,li,
            red=lambda w:Poly(w).red(),eq=lambda a,c:not (Poly(a)-c).rat(),one=Poly(1))
    result=M.all(raw)
    regs={f'B{i}':u for i,u in enumerate(raw)}
    return {j:{n:(phase((v*f).reduce())*a).red()for n,a in (result if j==1 else regs).items()}
            for j,f in [(0,g),(5,m),(1,x-g)]}
def probe():
    funcs=functions()
    fs=Counter()
    for j,rows in funcs.items():
        for name,u in rows.items():
            a=set(description(r)for r in u.d.values())
            print(j,name,len(u.d),len(a),flush=True)
            for (i,l,d),c in u.d.items():
                for e in l:fs[e]+=1
                for e in d:fs[e]+=1
    print('args',len(args))
    roots={};knots=set()
    for d in args.values():
        for r in (d,(1-d).reduce()):
            for p in (r.num,r.den):
                if not p:continue
                for f,n in p.factor()[1]:
                    if degree(f)==1:
                        a=root_t(f)
                        roots[description(a)]=a
                    elif degree(f)>1:knots.add(variable(f))
    print('roots',len(roots),list(roots))
    print('other polynomials',len(knots),sorted(knots))
    for e in {e for j,f in funcs.items()for u in f.values()for i,l,d in u.d for e in d}:
        r=args[e]
        _,i=lead(r.num);_,j=lead(r.den)
        if i<j:print('dilog pole',e)

def groups(u):
    by={}
    for (i,l,d),R0 in u.d.items():
        w=R0.num.leading_coefficient()
        h=Rat(R0.num/w,R0.den);key=description(h)
        by.setdefault(key,(h,[]))[1].append([i,l,d,str(w)])
    return list(by.values())

def map4(c,table,verbose=False):
    from v20four_gpl import write_term
    start=time.time();F=functions()
    out=[]
    for j in (0,5,1):
        for name,weight in table[j][c].items():
            r=trunc((substitute(weight.num,False)/substitute(weight.den,False)*J*(4 if j==1 else 1)).reduce(),2)
            for h,series in groups(F[j][name]):
                a=trunc((r*h).reduce(),2-min(u[0]for u in series))
                if not a:continue
                ps=split(a);parts=[]
                for p,n,v0 in ps:
                    if p is not None:
                        if (not p or not (p-1))and n>1:print('HIGH',j,name,description(p),n,flush=True)
                        key=description(p)
                    else:key=None
                    parts.append([key,n,*write_term(v0)])
                out.append([series,parts])
            if verbose:print(j,c,name,len(out),round(time.time()-start,2),flush=True)
    return out
def build(indices=range(6)):
    data=load()
    for c in indices:
        st=time.monotonic()
        row=map4(c,data,True)
        print('color',c,len(row),sum(len(g[1])for g in row),round(time.monotonic()-st,2),flush=True)
        with gzip.GzipFile(str(root/f'results/v20fourw_parts{c}.json.gz'),'wb',mtime=0)as f:
            f.write(json.dumps(row,separators=(',',':')).encode())
if __name__=='__main__':build()

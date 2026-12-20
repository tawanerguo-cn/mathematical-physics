from v8six import *
import mpmath as m
import subprocess,time,sys
from pathlib import Path
m.mp.dps=95
def norm(z,n):
    hh=lambda e:1-e
    def value(e):
        h=hh(e)
        return (m.exp(m.euler*e)*m.gamma(h)/m.gamma(2*h))**3/(2*h)*m.beta(2*h,h)/m.beta(h,h)*(z*(1-z))**(-e)
    return m.taylor(value,0,n)
@cache
def nodes(N):
    x,_=m.gauss_quadrature(N,'legendre')
    y=[(v+1)/2 for v in x]
    P=[m.mpf(1)]
    for v in y:P=[a-b*v for a,b in zip([0]+P,P+[0])]
    L=[]
    for v in y:
        l=[]
        for p in P[:0:-1]:l.append((l[-1] if l else 0)*v+p)
        h=m.polyval(l,v)
        L.append([c/h for c in reversed(l)])
    return y,L
def fmt(x):return m.nstr(x,24)
@cache
def weights(N,b,d,depth):
    y,L=nodes(N)
    b=int(b);d=int(d)
    first=-int(b<=0)
    W=[[fmt(x)]for x in y]
    for j in range(first,first+depth+1):
        s=[(-m.mpf(1)/d if j==-1 else 0)if b+i==0 else ((m.mpf(d)/(b+i))**j/(b+i) if j>=0 else 0)for i in range(N)]
        for w,l in zip(W,L):w.append(fmt(m.fdot(l,s)))
    return '\n'.join(' '.join(w)for w in W)
def degree(a):return next(i for i,t in enumerate(a)if t)
def division(num,den,p,depth):
    out=[]
    u=degree(den);den=den[u:]
    num=num[u-p:] if u>=p else [0]*(p-u)+num
    for j in range(depth+1):
        a=num[j] if j<len(num)else 0
        out.append(m.mpf(a-sum(x*y for x,y in zip(reversed(out),den[1:])))/den[0])
    return out
@cache
def coeffs(ij,ax,N,depth,p,divide):
    t=[]
    for k,n,d in decomp(ij,divide)[ax]:
        assert min(k)>=-3 and max(k)<=4
        assert degree(n)-degree(d)>=-p
        t.append(' '.join(map(str,k))+' '+' '.join(map(fmt,division(n,d,p,depth))))
    return '\n'.join(t)
@cache
def ep_coeff(ij,ax,e,divide):
    return '\n'.join(' '.join(map(str,k))+' '+fmt(m.polyval(n[::-1],e)/m.polyval(d[::-1],e))for k,n,d in decomp(ij,divide)[ax])
@cache
def ep_weights(N,b,d,ep):
    y,w=np.polynomial.legendre.leggauss(N)
    return '\n'.join(fmt(x)+' '+fmt(v*x**(int(b)-1-int(d)*ep))for x,v in zip((y+1)/2,w/2))
def prepare(ij,N,divide=True,power=1,ep=0):
    chunks=[];tags=[]
    _,n,v,_=graph(ij)
    for ax,T in decomp(ij,divide).items():
        p=max(degree(d)-degree(num)for _,num,d in T)
        for M in fan(ax):
            b,d=chart(ij,ax,M,T)
            M=M*power
            b=b*power;d=d*power
            depth=int(sum(b<=0))+p if not ep else 0
            if depth<0:continue
            assert depth<=8
            c=[f'{len(b)} {sum(1<<i for i in ax)} {n} {v} {len(T)} {depth} {p}',coeffs(ij,ax,N,depth,p,divide) if not ep else ep_coeff(ij,ax,ep,divide)]
            for a,x,y in zip(M.T,b,d):
                c.append(' '.join(map(str,(*a,x,y))))
                c.append(weights(N,x,y,depth)if not ep else ep_weights(N,x,y,ep))
            chunks.append('\n'.join(c))
            tags.append(ax)
    return chunks,tags,power
def evaluate(ij,N,z,divide=True,details=False,pre=None,evaluator="fast",ep=0):
    chunks,tags,power=prepare(ij,N,divide,ep=ep)if pre is None else pre
    inp=f'{len(chunks)} {N} {z} {ep}\n'+'\n'.join(chunks)+'\n'
    out=subprocess.check_output([str(ROOT/'build/six8'/evaluator)],input=inp.encode()).decode().splitlines()
    d=defaultdict(lambda:defaultdict(m.mpf))
    assert len(out)==len(tags)
    for tag,row in zip(tags,out):
        depth,*r=row.split()
        for j,x in enumerate(r):d[tag][j-int(depth)]+=m.mpf(x)*power**(len(tag)+2)
    ans=defaultdict(m.mpf)
    f=norm(m.mpf(z),max(-min(x)for x in d.values()))if not ep else [1]
    for tag,dd in d.items():
        if details:print(tag,list(map(float,dd.values())))
        for i,x in dd.items():
            for j,v in enumerate(f[:1-i]):ans[i+j]+=v*x
    return [ans[j]for j in range(min(ans),1)]
if __name__=='__main__':
    ij=tuple(map(int,sys.argv[1]));z=sys.argv[2]
    for N in map(int,sys.argv[3:]):
        t=time.monotonic()
        print(ij,N,z,list(map(float,evaluate(ij,N,z))),round(time.monotonic()-t,2),flush=True)

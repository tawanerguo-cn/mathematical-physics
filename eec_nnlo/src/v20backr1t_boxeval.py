"""Rational q reconstruction and reduction of the collinear box period."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_boxlast import *
from v20rvjet_rat import reg,norm,combine
from v20mzv import hpl
from v20input import save_lines
import gzip
def getrows(n='',lo=3,hi=18):
    tables=prep(inputs(n));start=time.monotonic()
    for q in range(lo,hi+1):
        T=output(tables,q)
        print('q',q,len(T),round(time.monotonic()-start,3),usage(),flush=True)
        yield [q,[[*k,str(v)]for k,v in T.items()]]
def path(n):return results/f'v20backr1t_boxsamples{n}.jsonl.gz'
def sample(n=''):save_lines(path(n),getrows(n))
def read(n=''):
    K={}
    with gzip.open(path(n),'rt',encoding='utf8')as f:
        for line in f:
            q,rows=json.loads(line)
            K[q]={(c,k,m,tuple(w)):Q(v)for c,k,m,w,v in rows}
    return K
def reconstruct(K,extra=()):
    D=(Y-1)**2*(2*Y-1)*(3*Y-1)*(3*Y-2)
    for a,d in extra:D*=a*Y-d
    inv=Series(D.coeffs(),prec=3).inv()
    N=D.degree()+3+5
    assert len(K)>N
    roots=sorted(K)[:N]
    W=prod((Y-k for k in roots),start=Poly([1]))
    weights={k:(W//(Y-k))*Q(k*k*D(k),W.derivative()(k))for k in roots}
    out={};bad=Counter()
    for key in sorted(set().union(*K.values())):
        c,k,m,w=key
        T=sum((weights[q]*K[q].get(key,Q(0))for q in roots),Poly([]))
        if T.degree()>k+D.degree()+2 or any(T(q)!=q*q*D(q)*K[q].get(key,Q(0))for q in sorted(K)[N:]):
            bad[c,k]+=1;continue
        for l in range(3):
            r=sum(T[j]*inv[l-j]for j in range(l+1))
            if r:out[c,k,l-3,m,w]=r
    assert not bad,bad
    return out
def payload(T,n=''):
    name=results/f'v20backr1t_boxwords{n}.json'
    name.write_text(json.dumps([[*k,str(v)]for k,v in sorted(T.items())],separators=(',',':')),encoding='utf8')
    print('words',len(T),Counter((k,n)for c,k,n,j,w in T))
    U=sorted(set(w for c,k,n,j,w in T if not set(w).issubset({0,1})))
    print('mixed',len(U),U)
def loadwords(n=''):
    name=results/f'v20backr1t_boxwords{n}.json'
    return {(c,k,l,m,tuple(w)):Q(v)for c,k,l,m,w,v in json.loads(name.read_text(encoding='utf8'))}
if __name__=='__main__':
    import sys
    n=sys.argv[1]if len(sys.argv)>1 else ''
    if len(sys.argv)<3:sample(n)
    payload(reconstruct(read(n)),n)

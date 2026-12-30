"""Exact Hepp splits of the universal five-dimensional projective charts."""
from v4r_project import ROOT,write,lru_cache,json,fmpq_mpoly_ctx
from itertools import product
from collections import Counter
C=fmpq_mpoly_ctx.get(tuple('XPQTSLNHJ'))
X,P,Q,T,S,L,N,H,J=C.gens()
Z0=X+P+Q
# Positive supports. All coefficients are set to positive integers because
# the fan is independent of 0<z<1. U0 and V0 are proportional to X+P, P+Q.
U0,V0=X+P,P+Q
D1=X*(T+S)+P*S
D2=Q*Z0*(T+S)+P*S*Z0
def polynomials(e,f):
    a=L*X*Z0*T
    b=N*Q*Z0*T
    m=S*((1-e)*L*U0*Z0+(1-f)*N*V0*Z0)
    D=m*m+2*m*(a+b)+4*a*N*Q*T*(P if e==f else Z0)
    return [U0,V0,D1,D2,J*(a+b+m)**2+H*D]
def charts():
    for fix in product((0,1,2),(3,4),(5,6),(7,8)):
        yield tuple(i for i in range(9) if i not in fix)
def minimal(tab):
    tab=set(tab)
    low=tuple(map(min,zip(*tab)))
    if low in tab:return ()
    keep=[]
    for x in sorted(tab,key=lambda x:(sum(x),x)):
        if not any(all(a<=b for a,b in zip(y,x)) for y in keep):
            keep.append(x)
    return tuple(keep)
def children(S):
    # Choose a binomial from the first unfinished polynomial.
    a,b=S[0][:2]
    i=max(range(5),key=lambda i:a[i]-b[i])
    j=min(range(5),key=lambda j:a[j]-b[j])
    assert a[i]>b[i] and a[j]<b[j]
    return (i,j),(j,i)
def split(M,i,j):
    return tuple(row[:i]+(row[i]+row[j],)+row[i+1:] for row in M)
@lru_cache(None)
def recurse(S):
    if not S:return ('',)
    ans=[]
    for i,j in children(S):
        S1=tuple(filter(bool,(minimal(split(W,i,j)) for W in S)))
        ans.extend(str(i)+str(j)+path for path in recurse(S1))
    return tuple(ans)
def fan(e,f):
    result=[]
    U=polynomials(e,f)
    for axes in charts():
        S=tuple(filter(bool,(minimal(tuple(tuple(int(v[i]) for i in axes) for v in p.monoms())) for p in U)))
        paths=recurse(S)
        result.append(paths)
    return result
def run():
    out={}
    for e,f in product((1,-1),repeat=2):
        ans=fan(e,f)
        out[f'{e},{f}']=ans
        print(e,f,sum(map(len,ans)),max(len(x)//2 for row in ans for x in row))
    write('v4r_fan.json',dict(note='Axes ordered X P Q T S L N H J, omit the four pivots. Path ij means x_j = y_i y_j and x_i = y_i.',charts=list(charts()),fans=out))
if __name__=='__main__':run()

def factor_vectors():
    """For each chart return the monomial map rows followed by the minima
    of the five nonunit factors U,V,Delta1,Delta2,F, and the Jacobian shift."""
    import numpy as np
    obj=json.loads((ROOT/'results/v4r_fan.json').read_text())
    out={}
    for k,group in obj['fans'].items():
        e,f=map(int,k.split(','))
        pol=[np.array(v.monoms(),dtype=int) for v in polynomials(e,f)]
        rows=[]
        for axes,paths in zip(obj['charts'],group):
            M=np.zeros((9,5),int)
            M[axes,:]=np.eye(5,dtype=int)
            for path in paths:
                N=M.copy()
                for i,j in zip(path[::2],path[1::2]):
                    N[:,int(i)]+=N[:,int(j)]
                mins=[]
                for P0 in pol:
                    W=P0@N
                    low=np.min(W,axis=0)
                    assert np.any(np.all(W==low,axis=1))
                    mins.append(low)
                rows.append(np.vstack((N,*mins,N.sum(axis=0))))
        out[k]=np.array(rows)
    return out

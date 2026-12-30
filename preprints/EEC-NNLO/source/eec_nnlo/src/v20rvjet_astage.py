"""Eliminate the energy ratio z and finally t with pole-order bucketing."""
from v20rvjet_acomp import *
from v20rvjet_ibp import addterm
import pickle

def grouped(stage,E,X,verbose=True):
    # Bucket by decreasing distance from simple poles; the leading term
    # on the diagonal is solved once for all outer coefficients.
    t=time.time()
    work=defaultdict(dict)
    for (p,k,G),x in X.items():
        if not x.length():continue
        if stage==1:
            a,c,v,w=p[2:];sg=sign(c+v);mul=(p[0]+v+w,p[1],0)
            P=p[2:]
        else:
            P=p;mul=();sg=sign(p[1]+p[2])
        for (i,n,u),g in parts(stage,P).items():
            addterm(work[i,n],(add(mul,u),k,G),x*(sg*g))
    if verbose:print('partial',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    if stage==1:
        for key,A in work.items():work[key]=compress(A,2)
    if verbose:print('kept',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    out={}
    d=E.M[stage][0].nrows()
    while work:
        i,n=max(work,key=lambda q:abs(q[1]+1))
        T=work.pop((i,n))
        if n==-1:
            for (p,k,G),x in T.items():
                if x.length():addterm(out,(p,k+i*d,G),x)
            continue
        # One IBP step. Solve (n+1+bR) in a truncated series.
        coeff=E.coeff(stage,i,n)
        pair={}
        for (p,k,G),x in T.items():
            if not x.length():continue
            for l,j,c in coeff[k]:
                addterm(pair,(p,l,j,G),x*c)
        for (p,l,k,G),x in pair.items():
            if not x.length():continue
            V=[0]*len(E.M[stage]);V[i]=n+1;V[l]=-1
            for (h,m,r),g in parts(stage,tuple(V)).items():
                if h==i and m==n:continue
                assert abs(m+1)<abs(n+1)
                addterm(work[h,m],(add(p,r),k,G),x*g)
    if stage==1:out=compress(out,2)
    if verbose:print('out',stage,summary(out),round(time.time()-t,2),flush=True)
    return out

def path(tag,j):return results/f'v20rvjet_abox_{tag}_{j}.json'
def stash(tag,j,D):
    idx=[(k,g,[str(w)for w in v.coeffs()])for (p,k,g),v in D.items()if v.length()]
    path(tag,j).write_text(json.dumps(idx,indent=None)+'\n',encoding='utf8')
def readstash(tag,j):
    return {(k,tuple(g)):Series([Q(z)for z in row],prec=NQ)for k,g,row in json.loads(path(tag,j).read_text(encoding='utf8'))}
def process(E,T,tag,j):
    Y=stage0(E,T)
    A=grouped(1,E,Y)
    D=grouped(2,E,A)
    stash(tag,j,D)
if __name__=='__main__':
    tag=sys.argv[1]if len(sys.argv)>1 else 'one'
    W=weights(int(tag=='one'))
    for j in range(3):
        if path(tag,j).exists():continue
        E=BoxEuler(j)
        process(E,W[j],tag,j)
        E.clear()

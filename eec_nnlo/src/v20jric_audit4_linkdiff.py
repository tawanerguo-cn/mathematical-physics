"""Trace homogeneous scalar rows that the Mellin normal fan excludes."""
from v20jric_audit4_quot import *
import gzip
def missing():
    W=defaultdict(list)
    fp=results/'v20jric_audit4_linkdiff.jsonl.gz'
    with gzip.open(fp,'rt',encoding='utf8')as g:
        for row in g:
            c,N,det,m,z=json.loads(row)
            W[c,tuple(N),pairs.index(tuple(det))].append(([tuple(t)if isinstance(t,list)else t for t in m],None,Poly(list(map(Q,z)))))
    return W
def main():
    C=Counter();L={};colors=Counter()
    W=missing()
    for (c,N,k),T in W.items():
        for (ex,g,p)in T:
            u,n,v,w,A,l,e=ex
            act=tuple(i for i,p in enumerate(u)if i!=k and p<0)
            # F_L is a monomial in the 01 invariant, so after fixing the
            # detector pair only one unmapped distance can be non-polynomial.
            assert N in ((0,1,3),(0,3),(0,1,3,11),(0,1,3,11,15),(0,1,3,15),
                         (0,3,11),(0,3,11,15),(0,3,15))
            assert not n and len(set(act)|({0} if k else set()))<=1
            colors[c]+=1
            C[N,k,n,act]+=1
        L[c,N,k]=len(T)
    print('scaleless',len(L),sum(L.values()),colors)
    out=dict(groups=len(L),rows=sum(L.values()),scaleless_by_color=dict(colors))
    (results/'v20jric_audit4_scaleless.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()

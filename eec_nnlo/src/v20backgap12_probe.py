from v20backgap12_stage import *
from v20backgap12_recast import regroup,new
from v20jetr import pp,split,deg
def probe(k,name,start,col=-1):
    fam=regroup(new(k));fs=next(f for f in fam if tag(f)==name)
    key=(fs[start],*fs[:start],*fs[start+1:])
    rows=[row for row in fam[fs] if col<0 or row[0]==col]
    h,f,A,g=shape(key,rows)
    ids=tuple(j for j in (2,4,5,6)if any(w[j]for c,u,v,w in A))
    import v20backrrone_stage as s
    s.all_orders=lambda W,I:[(2,4,3,0,1)]
    D,T,order=initial(h,A,ids)
    N=5+int(f<=0)
    print('N floor',N,f,'input',sum(map(len,T.values())),usage(),flush=True)
    from v20backgap12_compress import push_small
    D,C,V=push_small(D,T,order,N,True)
    K=Set(D)
    print('coeff',C.nrows(),usage(),flush=True)
    for j,p in enumerate(K.keys):
        print(pp(p),D[p].rank(),min((u[j] for v in V.values() for u in v),default=0),flush=True)
if __name__=='__main__':
    install(810)
    probe(int(sys.argv[1]),sys.argv[2],*map(int,sys.argv[3:]))

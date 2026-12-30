"""Sum analytic projected residues with the Laplace weights of true five-faces."""
from v20backrv_int import *
from v20backrv_five import read5
from v20backweight import partial,coeff
from v20backjet import readpoly
from fractions import Fraction
bounds=[0,170,300,430,630,700,708,721,840,870,910,950,1016]
def data(a,b):
    tab=json.loads(gzip.decompress(filename('int_%s_%s_5_5.json.gz'%(a,b)).read_bytes()))
    xp=filename('extra_%s_%s.json'%(a,b))
    if xp.exists():
        for row in json.loads(xp.read_text(encoding='utf8')):
            tab['failed'].remove(row[:2]);tab['rows'].append(row)
    return tab
def clean(v):return {k:x for k,x in v.items()if x}
def combine(table,extra=(),show=False):
    S=degrees('RV');records=0;failed=[];checks=Counter();ag=defaultdict(lambda:defaultdict(Q))
    prev=-1;total=defaultdict(Q)
    for tab in table:
        failed.extend(tab['failed']);records+=tab['records']
        for i,r,cols,vals in tab['rows']:
            if i!=prev:
                f,V=mfamily('RV',i);s=np.array(S[i][1]);prev=i
                pull=Pull(V,f.P)
            W=weight(V,s,r,cols,pull,1,5)
            C=partial(W)
            assert coeff(W)==sum((-1)**(5-j)*v*int(m)**(5-j)*comb(4,j-1)for (m,j),v in C.items())
            for seed,T in enumerate(vals):
                for c,k,q in T:
                    assert int(k)==0
                    for (m,j),v in C.items():
                        ag[i][seed,c,k,int(m),j]+=Q(q)*v
                        total[seed,c,k,int(m),j]+=Q(q)*v
    bad={}
    for i,T in ag.items():
        q=defaultdict(Q)
        for (seed,c,l,m,j),x in T.items():q[c,l,m,j]+=(-1)**seed*x
        if clean(q):bad[i]=clean(q)
    print('tested',records,'kept',len(ag),'failed',len(failed),'bad',len(bad),list(bad)[:8])
    if show:
        for i in list(bad)[:2]:print(i,bad[i])
    return clean(total),bad,failed
def sumto(limit=1016):
    A=[data(a,b)for a,b in zip(bounds,bounds[1:])if b<=limit]
    T,bad,failed=combine(A,show=True)
    if bad or failed:print('failures',failed[:5]);return
    out=[];Z=defaultdict(Q);M=defaultdict(Q)
    for (seed,c,k,m,j),x in sorted(T.items()):
        if seed:continue
        out.append([colors[c],k,m,j,str(x)])
        if not k:
            Z[c]+=(-1)**(5-j)*x*m**(5-j)*comb(4,j-1)
            for h in range(6-j):
                M[c]+=(-1)**(5-j)*x*m**h*comb(h+j-1,j-1)
    LL=[]
    for c in range(len(colors)):
        print(colors[c],Z[c],-Z[c]/120,M[c],-M[c]/120)
        LL.append([colors[c],str(-Z[c]/120),str(-M[c]/120)])
    print(out)
    if limit==1016:
        filename('sum.json').write_text(json.dumps(dict(terms=out,log5=LL),indent=1)+'\n',encoding='utf8')
    return T
from math import comb
if __name__=='__main__':sumto(*map(int,sys.argv[1:]))

"""Check tangential normalization, the odd color and an independent one-gap residue."""
from v20backgap01_logrun import *
from v20backrad_two import compact as onegap,outer as Gouter,inner as Ginner,innerG,jet
from v20backgap01 import put

def boundary_check():
    H=[lift5(s.Matrix([[0,S],[0,-1]])),lift5(s.Matrix([[0,0],[-2+2*S,-1+S]]))]
    M=tuple(map(mat,H))
    seed=s.zeros(10,1);seed[8]=1
    assert gin()[0]==seed
    for n in range(1,6):
        L=regular(M,[split(seed)]+[{}]*5,n)
        D=(gin()[n]-sum((A*x for A,x in zip(H,L)),s.zeros(10,1))).applyfunc(s.expand)
        assert D.is_zero_matrix,(n,D)

def reflection(T):
    # Antisymmetry under k1 <-> k2 and r -> 1/r.
    counts={}
    for tag,t in T.items():
        out={}
        for (col,z,m,i,j,n,r,p),v in t.items():
            if col!=6:continue
            h=min((i,j,r),(j,i,(1+(tag=='C'))*n-r-p))
            put(out,(z,m,h,n,p),v)
        counts[tag]=sum(1 for k in t if k[0]==6)
        assert not any(out.values()),tag
    return counts

def exact(k):
    out=defaultdict(P)
    for mirror in (False,True):
        for (col,z,m,tag,x,y,r,p),v in onegap(1,k,mirror).items():
            out[col]+=jet(v*Gouter(z,m)[0]*Ginner(tag,x,y,r,p,False)[0])
    return out

def prolong(cap=6):
    # The previous one-gap calculation gives the unweighted k=2,3 projections
    # through b^-2. Compare to the S^0 term of the shifted log calculation.
    T={k:logtable(k)for k in [2,3]}
    R={k:exact(k)for k in [2,3]}
    out=defaultdict(lambda:s.S.Zero)
    for k in [2,3]:
        for (col,z,m,i,j,n,r,p),v in T[k]['G'].items():
            if min(i,j)<=0:continue
            g=Gouter(z,m)[0]*innerG(i,j)*B0(r,-r-p)
            q=v.series(1)
            for n1,u in q.items():
                for j1,y0 in enumerate(g.coeffs()):
                    if n1+j1<=1:out[k,col,n1+j1]+=u*s.Rational(str(y0))
    for tag in 'AC':
        data={k:Series(v.coeffs(),prec=4)for k,v in getw(tag,cap).items()}
        for e in [7,-7]:
            engine=LogEngine(tag,2,e)
            Y=data.copy()
            for i in (1,2):Y=grouped(i,engine,Y,False)
            K=engine.periods(2)
            for (_,i,(col,k)),v in Y.items():
                if i%10>=8:continue
                for a,z0 in enumerate(v.coeffs()):
                    if not z0:continue
                    for n in range(4-a):out[k,col,n+a-2]+=K[n][i+2]*s.Rational(str(z0))/2
            engine.clear()
    records={}
    for k in [2,3]:
        records[k]={}
        for j,c in enumerate(colors):
            r=[str(s.expand(out[k,j,l]))for l in [0,1]]
            assert [str(R[k][j][l])for l in [0,1]]==r,(k,c,r,R[k][j])
            records[k][c]=r
    return records

def run():
    install(865)
    boundary_check()
    print('boundary through weight 5',flush=True)
    sym=reflection(logtable(2))
    with open(results/'v20backgap01_log.json',encoding='utf8')as f:
        src=json.load(f)
    for x in src.values():
        assert all(v=='0'for v in x['S'].values())
        assert all(row['-5']=='0'for row in x.values())
    print('odd terms',sym,flush=True)
    rec=prolong()
    print(rec)
    data=dict(boundary_weights=[0,1,2,3,4,5],odd_terms=sym,one_gap=rec,
              one_gap_check='Unweighted l^0 coefficient. Values b^-3,b^-2 equal the independent t + m one-gap tables before the common prefactor and inversion.')
    (results/'v20backgap01_logcheck.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()


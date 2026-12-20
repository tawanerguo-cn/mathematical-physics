"""Contract the 67 ordinary boxes against the exact period matrices."""
from v20rvjet_bsix import *
from v20rvjet_bweight import COLORS,BOX,classify
@lru_cache(None)
def vectors(j,flip):
    return tuple(split(V)for V in kernel6(j,flip))
def contract(tag,j,flip):
    K=vectors(j,flip)
    D=readstash(tag,j)
    V=defaultdict(lambda:Mat(8,384))
    for (k,g),x in D.items():
        if j==2 or (j==1 and flip):assert k%32//4!=3-j
        for n,v in enumerate(x.coeffs()):
            if v:V[g][n,k]+=v
    out=defaultdict(lambda:s.S.Zero)
    for g,R0 in V.items():
        for i in range(R0.ncols()):assert not R0[0,i],(tag,j,i)
        for h,level in enumerate(K):
            for c,p in level.items():
                w=R0*p
                for n in range(1,8-h):
                    a=w[n,0]
                    if a:
                        A=s.Rational(str(a))*c
                        for l in range(8-n-h):
                            out[n+h+l-6]+=A*reg(g)[l]
    return {k:s.expand(v)for k,v in out.items()}
def run(groups):
    P=range(-6,2)
    values=defaultdict(dict)
    refs=json.loads((results/'v20rvjet_split.json').read_text(encoding='utf8'))['values']['box']
    diff={}
    for group in groups:
        for c in COLORS:
            tag='b'+c+group
            if not all(path(tag,j).exists()for j in range(3)):
                print('missing',tag,flush=True);continue
            totals=merge(*(contract(tag,j,int(group=='q'))for j in range(3)))
            values[c][group]=totals
            if group=='iso':
                diff[c]=max(float(abs(totals[p].evalf(37)-s.Float(refs[c][p+6],37))) for p in P)
                print(c,'absolute residual',diff[c],flush=True)
                assert diff[c]<1e-13
            print(tag,totals,flush=True)
    families=[[c,list(E),list(N)]for c,E,N,T in rows()if N==BOX and c in COLORS and classify(E)in values[c]]
    totals={c:merge(*D.values()) for c,D in values.items()}
    if len(families)==67:
        data=dict(families=families,subtotals_A3_RV_b=values,independent_iso_max_abs_error=diff,A3_RV_b=totals)
        (results/'v20rvjet_box.json').write_text(json.dumps(data,indent=2,default=str)+'\n',encoding='utf8')
        print('complete',totals)
if __name__=='__main__':
    run(sys.argv[1:]or ('iso','p','q'))


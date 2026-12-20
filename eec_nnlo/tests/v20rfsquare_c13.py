"""A second all-row evaluation of the C=13 cluster.
Check finite terminating b=1/3 sums and rational period weights from pre-inserted variables.
"""
from v20rfsquare_control import reference,functions,factor,C,mp
from v20rfsquare_gen import *
from v20rfsquare import results,cname,groups
from flint import ctx
import json

def run():
    ctx.prec=340;mp.dps=72
    R=Reduce(6)
    b=Q(1,3)+Q(1,10**18)
    S=Reduce(point=b)
    rows=seeds(1);F=functions(C(b),250)[13]
    out=[]
    for i,I,J,T in groups(1):
        if I[0]!=13:continue
        f=json.loads(cname(1,i).read_text(encoding='utf8'))
        for c in sorted(set(w[0]for w in T)):
            expected=defaultdict(R.zero)
            for x in f['rows'].values():
                if x['c']==c:
                    for j,h,l,v in x['periods']:expected[j,h,l]+=R.pack(list(map(Q,v)))
            got=at(1,I,J,c,R,rows)
            for key in set(got)|set(expected):
                assert not R.nonzero(got.get(key,R.zero())-expected[key]),(i,c,key)
            P=at(1,I,J,c,S,rows)
            near=sum(C(v)*F[a,0]for (a,h,l),v in P.items())*factor(13,C(b))/C(b)
            U=[w for w in T if w[0]==c]
            direct=reference(I,J,U)
            val=mp.mpf(near.real.mid().str(52,radius=False))
            err=abs(val-direct)/(1+abs(direct))
            out.append(dict(i=i,c=c,count=len(U),periods_equal=True,direct=str(direct),nearby=str(val),error=float(err)))
            print(i,c,len(U),float(err),flush=True)
    data=dict(count=sum(x['count']for x in out),projection_count=len(out),worst=max(x['error']for x in out),
              b_direct='1/3',b_near='1/3 + 10^-18',projections=out)
    (results/'v20rfsquare_N1_c13.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    assert data['count']==63923 and data['worst']<1e-12
if __name__=='__main__':run()


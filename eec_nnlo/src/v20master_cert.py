"""Support checks and coefficient enclosures for v20master at z=1/2."""
from hashlib import sha256
from v20master import R, Q, ctx, root, uv, cold, split, edges, Mass, calculate, outer_error
import json

def audit():
    eng=Mass('0.5',16)
    blocks=set()
    count=0
    weight=Q(0)
    shapes=[]
    terms=[]
    for idx,(e,T) in enumerate(uv()):
        if not cold(e):
            continue
        assert set(e)<={3,5,6,9,10,12,13,14}
        assert e.count(13)+e.count(14)<=2
        shapes.append(idx)
        terms.append(len(T))
        for c,j,t,n,d in T:
            assert j>=0 and c in range(3)
            a,p,q,r,s,f=[int(t[i])-e.count(mask) for i,mask in enumerate(edges)]
            assert -2<=a<=3
            for i,flip,u in split(p,q):
                for l,reverse,v in split(r,s):
                    assert -2<=i<=2 and -2<=l<=2 and i+l>=-2
                    assert abs(u*v)<=9
            for key,fac in eng.terms(e,t):
                blocks.add(key)
                count+=1
                weight+=abs(Q(n,d))
    for A,C,D,rate,Rx,p,s,label in blocks:
        assert 1<=A<=5 and 1<=C<=6 and -1<=D<=4 and 1<=rate<=2
        assert 0<=Rx<=2 and 1<=C+D-Rx and A+C+D-Rx<=11
        assert -3<=p<=3 and s in (0,1) and label in (0,1,2)
    assert weight<20000 and len(shapes)==17
    return dict(groups=shapes,records_by_group=terms,records=sum(terms),
                distinct_moments=len(blocks),expanded=count,
                sum_abs_trace_weight=str(weight),
                input_sha256=sha256((root/'results/v20_UV.jsonl.gz').read_bytes()).hexdigest())

def save(N=268,dps=242):
    ctx.cap=4
    ctx.dps=70
    support=audit()
    total,groups=calculate(N=N,dps=dps,certify=True)
    def write_row(row):
        return [[a[i].str(45) for i in range(4)] for a in row]
    for row in [total,*groups.values()]:
        for v in row:
            assert v.prec>=4
            assert all(v[i].is_finite() and v[i].rad()<R('1e-32') for i in range(4))
    obj=dict(z='1/2',b='-epsilon',N=N,dps=dps,
             channels=['FF','FA','Ff'],powers=[-2,-1,0,1],
             type='Unsubtracted T4 subset only. Bounds include both seed errors and the outer series tail.',
             support=support,outer_error=str(outer_error(N)),
             partial_T4=write_row(total),partial_UV_FAA_finite=(total[1][3]*11/3).str(45),
             by_group={i:write_row(row) for i,row in groups.items()})
    (root/'results/v20master_cert.json').write_text(
        json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return obj

if __name__=='__main__':
    record=save()
    for name in ('support','outer_error','partial_T4','partial_UV_FAA_finite'):
        print(name,record[name])

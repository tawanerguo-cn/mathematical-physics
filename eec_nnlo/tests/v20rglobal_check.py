"""Integer diagonal recurrence, shifted FLINT composition and independent Fff GPL balls."""
from v20rglobal import *
from v20rglobal_ff import outer_ff,inner_ff
from v20rglobal_bounds import principal,whole_circle,certified_tail,CENTER,RADIUS,RHO
from flint import fmpq_series as SS
def integer_test():
    cap=ctx.cap
    try:
        ctx.cap=32
        x=SS([0,1])
        n=0
        for d in (8,17,4096,8192,2**228):
            f=(1+x)**2/(1+(Q(4,d)-2)*x+x*x)
            for m in (0,1,3,12,24):
                K=list(jets(m,28,d,4))
                for l in range(5):
                    a=f**m*f.log()**l
                    for j in range(29):
                        assert Q(K[j][l],d**j*factorial(j))==a[j]
                        n+=1
        return n
    finally:ctx.cap=cap

def agreement():
    a=rows_exact('Fff',38)
    count=0
    for d in (12,4096,8192):
        for m,k in ((0,0),(11,40),(38,20),(38,38)):
            y=polynomial(a[:m+1],d,k)
            v=composed(a[:m+1],d,k)
            assert len(v)==k+1 and all(i.overlaps(j)for i,j in zip(y,v))
            count+=k+1
        P=list(layers(a,d))
        Y=composed(a,d)
        for j in range(len(a)):
            assert sum(q[j]for q in P[j:]).overlaps(Y[j])
            count+=1
    for d in (12,4096,8192):
        base=[[1,2,3],['4/7',-3,0],[0,1,0],[2,3,-1]]
        v=polynomial(base,d,exact=True)
        a=composed(base,d)
        assert all(i.overlaps(element(j))for i,j in zip(a,v))
        count+=len(v)
    return count

def numeric():
    A=principal()
    assert max(A)<arb(2)**27892
    M=load('rglobal_bounds')['examples']
    for z,d in zip((Q(1,10000),Q(1,100),Q(1,2),Q(9,10),Q(99,100)),M,strict=True):
        assert (sum(certified_tail(z,d['M']))<arb('1e-32'))
    assert z_bound(CENTER,arb(RHO))/arb(RADIUS)<arb(RHO)
    assert z_bound(4096,arb(1)/3)*200<arb(1)/3
    assert z_bound(12,arb(4)/17)<arb(4)/17
    B=whole_circle(4096,arb(9)/10)
    assert B.is_finite() and B>1
    count=0
    e1=load('rglobal_ff')
    e2=load('rglobal_ff_1600')
    for a,b in zip(e1['points'],e2['points'],strict=True):
        assert a['z']==b['z']
        x=arb(a['enclosure']);y=arb(b['enclosure'])
        assert x.overlaps(y) and y.overlaps(arb(b['reference']))
        assert y.rad()<arb('1e-13')
        count+=1
    assert count==9
    return count

if __name__=='__main__':
    with ctx.workdps(140):
        d=dict(integer_coefficients=integer_test(),reexpanded_coefficients=agreement(),Fff_angles=numeric())
        (RES/'v20rglobal_check.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
        print(d)

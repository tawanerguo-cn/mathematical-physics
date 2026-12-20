"""Bookkeeping of the bare CDR FAf PP result after the 20 common-basis terms."""
from v7ward_all import *
from v7ward import ROOT,json
from decimal import Decimal as D,localcontext

def report():
    def read(name):return json.loads((ROOT/'results'/name).read_text())
    src=read('v7ward_all.json');old=read('v4r_summary.json');shared=read('v7ward_shared.json')
    new=set(map(tuple,shared['cdr_order']))
    remain=set(map(tuple,old['remaining']))
    assert len(new)==20 and new<remain and len(remain-new)==6
    order=shared['cdr_order'];groups=shared['classes']
    total=[]
    for point in old['points']:
        k=next(k for k in GRID if D(k)==D(point['z']))
        now=src['fine']['laurent'][k]
        def sum20(t):
            return [sum(len(o)*D(t[str(o[0][1])][a]) for o in groups.values()) for a in range(6)]
        val=sum20(now)
        assert all(abs(x-D(y))<D('1e-18')*(1+abs(x)) for x,y in zip(val,now['all20']))
        joined=[D(x)+y for x,y in zip(point['all43_including_decay55'],val[2:])]
        total.append(dict(z=point['z'],new20=val[2:],combined112=joined))
    def change(key,j):
        def delta(k):
            a,b=[D(src[level]['laurent'][k][key][j]) for level in ('coarse','fine')]
            return abs(a-b)/(1+abs(b))
        return max(map(delta,GRID))
    changeall=[change('all20',j)for j in range(6)]
    individual=[max(change(key,j) for key in now if key!='all20')for j in range(6)]
    first2=[max(abs(D(src['fine']['laurent'][k]['all20'][j])) for k in GRID)for j in range(2)]
    ctx.dps=66
    h=A('6.23');eps=1-h
    _,pt=sample(h,polynomials(),(40,7,22,152),grid=('.5',))
    nu=((arb.const_euler()*eps).exp()*h.gamma()/(2*h).gamma())**3/(2*h)*beta(2*h,h)/beta(h,h)
    norm=nu*A('.25')**(h-1)*A('.5')**(2*h)
    direct=shared['comparisons'][-1]['CDR_direct']
    check=[]
    for g in groups.values():
        x=pt['.5'][g[0][1]]/norm
        for pair in g:
            check.append(abs(float(x.real)/direct[order.index(pair)]-1))
    C=sh.project(sh.QQ(623,100))[4][0].charpoly()
    factors=[(str(poly),mult)for poly,mult in C.factor()[1]]
    assert all(poly.degree()==1 and -poly[0]/poly[1]<=0 for poly,mult in C.factor()[1])
    return dict(note='PP FAf, bare CDR, only 112/118 nonzero interferences. combined112 includes v4r all43_including_decay55. Do not add them again.',powers=[-3,-2,-1,0],
       remaining=sorted(remain-new),points=total,largest_5th_4th_numerical=first2,
       max_change_all_scaled=changeall,max_change_group_scaled=individual,
       direct_d14_46_at_half=max(check),L0_at_h623over100=factors)

if __name__=='__main__':
    with localcontext() as c:
        c.prec=34
        ans=report()
        print(ans['points'][4],ans['max_change_all_scaled'],ans['max_change_group_scaled'],ans['direct_d14_46_at_half'])
        (ROOT/'results/v7ward_join.json').write_text(json.dumps(ans,default=str,indent=2)+'\n')

from v20sing_total import *
from v20sing_rrbound import Bounded
from v20sing_rrresidue import X,P1
from v20sing_rrmom5 import terms,ctx,Q,arb
from v20sing_radial import RAW
def main():
    assert len(RAW['diagrams'])==52
    assert all(len(d[-1])==6 for d in RAW['diagrams'])
    assert max(sum(int(m&(1<<leg)!=0 and m.bit_count()==2)for m in d[-1])
               for d in RAW['diagrams']for leg in range(5))==2
    with ctx.workdps(90):
        u=X*X-2*X-1
        F=Bounded([(P1,u,P1),(-P1,u,P1),(P1,(1+X)**2,P1)])
        x=F.value(100)
        assert x.contains(1)and len(F.cuts)==3
        for k in range(5):
            mass=sum(w for p,w,c in terms(Q(37,100),k))
            assert mass.contains(1)
    rows=[]
    for h,l in [('1/2',0),('1/2',1),('37/100',0),('3/4',0)]:
        x=moment(h,l)
        y=published(h)
        assert x['shape_count']==(1 if l==0 else 11)
        assert math.isclose(y['S'],math.fsum([y['nonreal'],y['RR']]),abs_tol=1.e-13)
        print(h,l,'finite',x['S'],'reference',y['S'])
        rows.append(x)
    (RESULT/'v20sing_total_moments.json').write_text(json.dumps(rows,indent=1,allow_nan=False)+'\n',encoding='utf-8')
def nested_check():
    # Alternate deterministic hierarchy, using the independent radial-only
    # primitive and nested axes. The fast hierarchy approximates the radial logs.
    raw=read('v20srr_nested_test.json')['angles']
    out=[]
    for h,row in raw.items():
        ref=nonreal(h)
        y=row['next_order']
        assert y['order']==5 and y['n']==24 and y['count']==2500000
        ans=assemble(ref,y['finite'])
        ans['sources']['RR']='v20srr_nested_test.json:next_order'
        ans['order']=5
        ans['rr_radial_nodes']=24
        ans['S_minus_Sobol']=ans['S']-published(h)['S']
        ans['unclipped_minus_clipped']=y['unclipped']['total']-y['finite']['total']
        out.append(ans)
        print(h,'conditioned',ans['S'],ans['S_minus_Sobol'])
    (RESULT/'v20sing_total_nested.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':
    main()
    nested_check()

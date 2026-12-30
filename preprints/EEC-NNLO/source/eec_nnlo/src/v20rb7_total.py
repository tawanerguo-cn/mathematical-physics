"""Audit the disjoint 7/11 input ledger and join only dual-verified half-angle tables."""
from v20master_rr import root,read,colors
from decimal import Decimal as D, localcontext
import json

GROUPS={
    '':(0,26,121,166,294,583),'twin':(4,123),'357':(357,),'twelve':(10,133),
    'cross':(30,170,341),'equal':(230,234),'48':(48,),'39':(39,),
    '296':(296,),'329':(329,)
}
ALL={i for group in GROUPS.values()for i in group}
def filename(tag,s=''):
    return root/'results'/('v20rb7'+('_'+tag if tag else '')+s+'.json')

def load(tag,s=''):
    return json.loads(filename(tag,s).read_text(encoding='utf8'))

def summary():
    ids={i:(e,len(t),{colors[c]for c,*_ in t})for i,e,t in read()
         if {7,11}.intersection(e) and {13,14}.isdisjoint(e)}
    assert set(ids)==ALL
    assert len(ids)==sum(len(t)for t in GROUPS.values())==20
    solved={}
    with localcontext()as ctx:
        ctx.prec=38
        total={c:[D(0)]*7 for c in colors}
        for label,group in GROUPS.items():
            path=filename(label)
            if not path.exists():continue
            obj=load(label)
            if obj['scaled_shift']>=1e-10:continue
            assert tuple(obj['ids'])==group and obj['powers']==list(range(-6,1))and obj['b']=='-epsilon'
            assert sum(ids[i][1]for i in group)==obj['records']
            assert len(obj['masks'])==len(group)
            lo=load(label,'_0')
            hi=load(label,'_1')
            assert hi['sum']==obj['values']
            assert {k:v for k,v in hi.items()if k!='sum'}==obj['shapes']
            chk=obj['M1_checks_b043']
            assert len(chk)==2 and chk==load(label,'_moment')
            err=chk[-1]['relative']
            for i,m in zip(obj['ids'],obj['masks']):
                assert i not in solved and tuple(m)==ids[i][0]
                key=','.join(map(str,m))
                co=obj['shapes'][key]['0.5']
                assert set(co)==ids[i][2]
                scale=max(abs(D(u)-D(v))/(1+abs(D(v)))for c,vs in co.items()for u,v in zip(lo[key]['0.5'][c],vs))
                assert abs(float(scale)-obj['shape_errors'][key])<1e-20
                delta=max(err[str((i,c))]for c in co)
                assert max(delta,float(scale))<1e-10
                solved[i]=dict(masks=m,count=ids[i][1],b=co,scaled_shift=float(scale),M1_relative=delta,source=path.name)
                for c,L in co.items():
                    assert len(L)==7
                    total[c]=[x+D(y)for x,y in zip(total[c],L)]
            for c,v in hi['sum']['0.5'].items():
                for j,x in enumerate(v):
                    val=sum(D(row['0.5'].get(c,['0']*7)[j])for k,row in hi.items()if k!='sum')
                    assert abs(D(x)-val)<D('1e-19')*(1+abs(val))
    return dict(scope='Bare RR 1+4. Masks 7/11 without 13 or 14. Centre angle z=1/2 only. b=-epsilon.',
        powers=list(range(-6,1)),rows=solved,total=total,records=sum(t['count']for t in solved.values()),
        color_blocks=sum(len(t['b'])for t in solved.values()),
        pending={i:dict(masks=e,count=n)for i,(e,n,c)in ids.items()if i not in solved})

if __name__=='__main__':
    obj=summary()
    filename('total').write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf8')
    print(len(obj['rows']),obj['records'],obj['color_blocks'],list(obj['pending']),{c:v[-1]for c,v in obj['total'].items()})



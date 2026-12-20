"""Check the FFf K3q;4 by summing disjoint propagator sectors of the full trace."""
from v20jet4 import *
from v20jetpair import classify
from v20jetline import sumrows
from v20endface_contact import matching
import sympy as s

def read(name):
    return json.loads((results/('v20'+name+'.json')).read_text(encoding='utf8'))
def unit(I):
    if not I:return 'pair'
    if 15 not in I:
        assert len(set(I))==1
        return 'triple'
    if min(I)==15:return 'total'
    r=I.count(15)
    if len(I)-r==2:
        assert len(set(I))==2
        return 'square'
    assert len(I)-r==1
    return 'mixed'+str(min(I))
def verify():
    count=Counter();groups=defaultdict(list);sevens=Counter();num=0
    for i,(I,J,P) in enumerate(series()):
        n=0
        for c,k,X,D,a,v in P:
            if c!=3:continue
            part=unit(I)
            if not I:assert classify(D)[1]==0
            if part=='mixed7':
                sevens[i,tuple(I),tuple(J),tuple(j for j,x in enumerate(D)if x<0)]+=1
            count[part]+=1;n+=1
        if n:groups[part].append([i,I,J,n])
        num+=n
    assert num==6394
    A=read('jetline_7_FFf')
    from v20casecheck import require_color
    require_color(A.get('label'),'FFf','v20jetline_7_FFf')
    if A.get('mask')!=7:raise ValueError('Expected mask 7 in v20jetline_7_FFf')
    assert A['complete']and sumrows(A['rows'])==A['total']
    T=A['rows']
    assert len(T)==len(sevens)
    for a in T:
        k=a['id'],tuple(a['I']),tuple(a['J']),tuple(a['edges'])
        assert sevens.pop(k)==a['count']
    # Independent Jacobi/Gaussian calculation on the overlap of 373 rows.
    P=read('jetF13_seven_shared')
    shared=0
    for a in T:
        if len(a['edges'])!=2:continue
        r,=[q for q in P if q['n']==len(a['I'])and q['J']==a['J']]
        for k,val in zip(range(-5,2),r['b']):
            assert s.expand(s.sympify(a['b'].get(str(k),'0'))-s.sympify(val))==0
        shared+=a['count']
    assert shared==373
    B=read('jetF13');C=read('jetF')
    assert B['records']==count['mixed13']and A['total']['count']==count['mixed7']
    assert B['combined'][0]['J']==C['combined'][0]['J']=='total'
    parts=dict(pair=['0']*7,triple=read('jetone_answer')['epsilon']['3'],
               square=['0']+read('jetsquare_answer')['epsilon'][3],
               mixed7=A['total']['epsilon'],mixed13=B['combined'][0]['epsilon'],
               total=C['combined'][0]['epsilon'])
    assert count.keys()==parts.keys()and all(len(t)==7 for t in parts.values())
    eps=range(-5,2)
    rr={k:s.expand(sum(s.sympify(a[k+5])for a in parts.values()))for k in eps}
    ref=read('endface_FFf')
    rv=read('rvjet_exact_FFf')['K3q3_epsilon']
    for i,u in rr.items():
        assert s.expand(u-s.sympify(ref['K3q4_epsilon'].get(str(i),'0')))==0
        assert s.expand(u+s.sympify(rv.get(str(i),'0'))-s.sympify(ref['K3q34_epsilon'].get(str(i),'0')))==0
    X=s.expand(rr[1]+s.sympify(rv['1']))
    m=matching('FFf',full_cut=X)
    for j in ['J3q','V0','W']:assert s.expand(m[j]-s.sympify(ref[j]))==0
    return dict(scheme='K3q;4 epsilon=-b. V0 is the coefficient in the alpha_s/(2*pi) expansion at mu=Q, Born denominator.',
                powers=list(eps),color='FFf',count=num,by_part=count,groups=groups,epsilon=parts,
                independent_overlap=shared,K3q4_epsilon=[str(rr[i])for i in eps],
                from_detector_partition_difference=['0']*7,
                X=str(X),J3q=str(m['J3q']),V0=str(m['V0']),V0_decimal=str(s.N(m['V0'],50)))
if __name__=='__main__':
    res=verify()
    (results/'v20jetledger_FFf.json').write_text(json.dumps(res,indent=2)+'\n',encoding='utf8')
    print(res['count'],res['by_part'],res['V0_decimal'])

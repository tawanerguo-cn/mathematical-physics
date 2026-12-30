"""Exact K-unit sum of all three double-triple sectors at z^(3b)."""
from v20rfdbl import *
from v20rfdbl_one import groups,proportional
from v20rfdbl_top import collect,expression,x,y,r,s,b
import sympy as sy

def verify_top():
    cuts=collect(1)
    assert {(j,p,c)for (j,p,c),V in cuts.items()if expression(V)[0]}=={(1,True,c)for c in (0,1,2)}
    for c,z in enumerate((Q(1),Q(-3,2),Q(1,2))):
        A,B=expression(cuts[1,True,c])
        assert A*r*s==B*x*x*(x-y)*(b+1)*(3*b+2)*(b**3-3*b**2+4*b+4)*z

def total():
    verify_top()
    g=load(1,'groups')
    counts=Counter()
    for I,J,n,cols in g['source']:
        assert sum(cols.values())==n
        counts.update(cols)
    assert sum(counts.values())==g['rows']==148528
    ind=load(1,'ind')
    assert {(tuple(row['label']),row['color'])for row in ind}=={
        ((p,),name)for p,tag,I,J,n,cs in g['split']if tag=='ind'for name in cs}
    dbl=[]
    for c in (0,1,2,4):
        item=load(1,'dbl_'+colors[c])
        assert item['original']is None and item['color']==colors[c]
        dbl.append(item)
    G=groups(1)
    ratios=proportional(G)
    one=[]
    for i,((c,I,p,J),V)in enumerate(G.items()):
        obj=load(1,'one_'+str(i))
        assert (obj['color'],tuple(obj['I']),tuple(obj['p']),tuple(obj['J']),obj['count'])==(colors[c],I,p,J,len(V))
        if 'proportional_to'in obj:assert ratios[i]==(obj['proportional_to'],Q(obj['ratio']))
        one.append(obj)
    assert sum(v['count']for v in one)==sum(n for _,tag,I,J,n,cs in g['split']if tag=='one')
    scalar=load(1,'parallel')
    assert not scalar['failed_endpoint_checks']
    assert scalar['b']['-2']==load(1,'parallel_residue')[0]
    assert scalar['b']['-1']==load(1,'parallel_residue')[1]
    t=sy.Symbol('b')
    def poly(obj):
        return sum((sy.sympify(v)*t**int(k)for k,v in obj['b'].items()if int(k)<=0),sy.S.Zero)
    top=poly(scalar)*(t+1)*(3*t+2)*(t**3-3*t**2+4*t+4)
    def vec(q):
        q=sy.expand(q)
        assert all(v.as_powers_dict().get(t,0)>=-3 for v in sy.Add.make_args(q)),q
        return [q.coeff(t,i)for i in range(-3,1)]
    by={}
    qcd={}
    digits={}
    spectrum={}
    for i,col in enumerate(colors):
        d=dict(independent=sum(poly(row) for row in ind if row['label']==[0]and row['color']==col),
               pinched_independent=sum(poly(row)for row in ind if row['label']!=[0]and row['color']==col),
               single_angular=sum(poly(row)for row in dbl if row['color']==col),
               one_triple=sum(poly(row)for row in one if row['color']==col),
               parallel=top*[1,-sy.Rational(3,2),sy.Rational(1,2),0,0,0,0][i])
        Z=vec(sum(d.values()))
        assert not any(v.free_symbols for v in Z)
        by[col]={k:list(map(str,vec(v)))for k,v in d.items()}
        qcd[col]=list(map(str,Z))
        spectrum[col]=[str(sy.expand(z/16))for z in Z]
        digits[col]=[str(v.evalf(32))for v in Z]
        print(col,counts[col],qcd[col],flush=True)
    return dict(scope='Bare RR z^(3b), b=-epsilon. All I=(7,11,15^k), k=0,1,2. K units. Spectrum = K/16.',
                records=g['rows'],counts=counts,powers=[-3,-2,-1,0],values=qcd,numeric=digits,spectrum=spectrum,parts=by)

if __name__=='__main__':save(1,'total',total())


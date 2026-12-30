"""Cross-check J=2 full angular-forest inclusion by a recoil-frame integral of orbit representatives."""
import sys,time,json
from cdrq5_j2_integral import normalized,denominator,ROOT,F,Poly
from cdr_phase import Projection,ctx

def verify(families,D):
    t=time.time()
    values={}
    h=F(D-2,2)
    U=Projection(D)
    for family in families:
        data=json.loads((ROOT/f'build/cdrq5_j2_{family}_{D}.json').read_text())
        for name,v in data.items():
            p=ctx(5).from_dict({tuple(m):F(a,b) for m,a,b in v})
            x=U.inclusive(p)
            f=sum((normalized(tuple(m))(h)*F(a,b) for m,a,b in v),F(0))/denominator(10)(h)
            print(D,name,x,x==f,time.time()-t,flush=True)
            assert x==f
            values[name]=str(x)
    return values
if __name__=='__main__':
    families=sys.argv[1] if len(sys.argv)>1 else 'qsig'
    D=int(sys.argv[2]) if len(sys.argv)>2 else 4
    result=verify(families,D)
    if set(families)==set('iqsg'):
        rows=json.loads((ROOT/'results/cdrq5_all_inc2.json').read_text())['parts']
        h=F(D-2,2)
        for k,v in result.items():
            assert F(v)==Poly(rows[k]['p'])(h)/Poly(rows[k]['q'])(h)
        print('All J=2 closed formulas match the reference.')

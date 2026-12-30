"""Independent LP from form factor x q->3 tree and direct checks of hard primitives."""
from v20r10_source import *
from v20r10_plane import plane
from v20endface import vv1,e
import sympy as s
def lpcheck(doc):
    D={(c,n,j):s.sympify(v)for c,n,h,j,v in doc['terms']if n==-1}
    Y=read(results/'v20k2.json')['q']
    V=s.expand(vv1(2))
    rows=[]
    for c in colors:
        P=Y.get(c[1:],{})
        for j in range(-5,1):
            z=s.expand(sum(s.sympify(v)*V.coeff(e,j-int(h))for h,v in P.items())*s.Integer(-1)**j/8)
            diff=s.expand(D.get((c,-1,j),0)-z)
            if diff:print(c,j,'observed',D.get((c,-1,j),0),'predicted',z,'difference',diff)
            rows.append([c,j,str(diff)])
    return rows

def generic():
    from v20r10_any import coefficient
    from v20r10_loop import output,coeff
    from v20r10_plane import angle,merge
    from v20r10_sum import totals
    # Lagrange coefficient vs optimized NLP across representatives.
    probes=(0,5,8,9,46,107,108,112,289,315,406)
    for i in probes:
        D=read(output(i))
        rec=read(path(i))
        ans={}
        for n in (-1,0):
            merge(ans,angle(dict(rows=list(coefficient(rec,n)))))
        base=angle(D)
        # Common complement denominators in the generic routine can differ.
        from v20r10_sum import s as sym
        from v20r10_plane import mask
        def eval_at(T,X,Y):
            x,y=s.Rational(X),s.Rational(Y);r=1-x-y
            vec=(x,y,r,x+y,x+r,y+r)
            out=defaultdict(lambda:[Q(0)]*6)
            for (c,n,w,l,d),val in T.items():
                t=Q(str(s.prod(a**k for a,k in zip(vec,d))))
                for j,z in enumerate(val.coeffs()[:6]):out[c,n,w,l][j]+=t*z
            return {k:v for k,v in out.items()if any(v)}
        for X,Y in (('2/9','3/7'),('1/4','1/6')):
            assert eval_at(base,X,Y)==eval_at(ans,X,Y),i
        coeff.cache_clear()
        print('generic',i,flush=True)
    return probes
if __name__=='__main__':
    from v20r10_sum import collect,totals
    D=read(results/'v20r10_sum.json')
    rows=lpcheck(D)
    assert all(x=='0'for _,_,x in rows)
    print('LP:',len(rows),'identities')
    A=totals(collect(),save=False,cross=True)
    V={(colors[c],n,j):v for (c,n,j),v in A.items()}
    ref={(c,n,j):s.sympify(v)for c,n,h,j,v in D['terms']}
    assert V==ref
    print('second chart',len(V),flush=True)
    probes=generic()
    write(results/'v20r10_check.json',dict(lp_differences=rows,rechecked_both_energy_charts=len(V),
          general_coefficient_at_two_rational_points=probes,lanes=len(D['lanes'])))

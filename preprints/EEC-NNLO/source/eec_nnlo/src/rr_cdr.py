"""Five-particle RR geometric coefficients. Exact tabulated color components.
No limit, subtraction, VV, or RV. Finite J is never a physical approximation here.
"""
from cdr_project5 import F,mp,read,rows,load,labels,ROOT,Projection
from functools import lru_cache
import json
@lru_cache(None)
def tables(D,J):
    if J==1:
        h=(D-2)/2
        return {fam:{k:rows(load(fam),k,h) for k in names} for fam,names in labels.items()}
    if J==2 and D in (4,16):
        src=json.loads((ROOT/f'results/cdr_J2_D{int(D)}.json').read_text())
        return {fam:{k:read(src['groups'][fam][k]['rows']) for k in names} for fam,names in labels.items()}
    raise NotImplementedError('J=1 at rational D, J=2 at 4 or 16 only. Generate another finite projection before use.')
def coefficient(z,D=4,J=1,ms=True,digits=32):
    D=F(D);pr=Projection(D)
    with mp.workdps(digits+40+2*int(D)):
        src=tables(D,J)
        norm=pr.norm() if ms else mp.one
        parts={f+'_'+k:norm*pr.value(t,z) for f,r in src.items() for k,t in r.items()}
        totals={k:mp.fsum(v for name,v in parts.items() if name.split('_')[1]==k) for k in ('FFF','FFA','FAA','FFf','FAf','S')}
        totals['Fff']=mp.zero   # no two independent flavor sums at five-body tree level
        return dict(parts=parts,RR_reg=totals,C_total=None)
def colored(z,D=4,J=1,Nc=3,charges=(2,-1,-1,2,-1),digits=32):
    with mp.workdps(digits+30):
        n=mp.mpf(Nc);e=[mp.mpf(q) for q in charges]
        if n<2 or int(n)!=n or not any(e):raise ValueError('invalid color/charges')
        cf=(n**2-1)/(2*n);f=mp.mpf(len(e))/2
        kappa=mp.fsum(e)**2/mp.fsum(t*t for t in e)*(n*n-1)*(n*n-4)/n**2
        w=dict(FFF=cf**3,FFA=cf*cf*n,FAA=cf*n*n,FFf=cf*cf*f,FAf=cf*n*f,Fff=cf*f*f,S=kappa)
        t=coefficient(z,D,J,True,digits)['RR_reg']
        return mp.fsum(t[k]*v for k,v in w.items())
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('z',nargs='?',default='0.5')
    parser.add_argument('--D',default='4')
    parser.add_argument('--J',type=int,default=1)
    a=parser.parse_args()
    print('UNSUBTRACTED finite-regulator five-body moments only; C_total unavailable')
    for k,v in coefficient(a.z,a.D,a.J)['RR_reg'].items():print(k,mp.nstr(v,20))
    print('SU3 nf5 regulated',mp.nstr(colored(a.z,a.D,a.J),20))

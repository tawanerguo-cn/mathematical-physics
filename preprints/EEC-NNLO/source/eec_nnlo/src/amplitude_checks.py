"""Numerical checks on the ggg angular cut. Run from the project root."""
import itertools
import json
from pathlib import Path
import mpmath as m
import amplitude_ggg as ag
import amplitude_gpl as gp
RESULTS=Path(__file__).resolve().parents[1]/'results'


def spinors(x,y,w):
    """Direct six-axis evaluation of the two helicity tensors, without Gram reduction."""
    d=m.sqrt(x+y)
    l1,l2,l3=(d,0),(-m.sqrt(y*w)/d,m.sqrt(x)/d),(m.sqrt(x*w)/d,m.sqrt(y)/d)
    def ang(a,b):return a[0]*b[1]-a[1]*b[0]
    def sq(a,b):return -m.conj(ang(a,b))
    a1,a2,a3=ag.alpha(x,y,w)
    b1,b2,b3=-2*(1-1/y),-2*(1-1/w),-4
    X,Y,W=ang(l1,l2),ang(l1,l3),ang(l2,l3)
    v,mixed=0,0
    h=1/m.sqrt(2)
    for i,j in ((1,0),(0,1),(h,h),(-h,h),(h,h*1j),(h,-h*1j)):
        s=(i,j)
        r=(-m.conj(j),m.conj(i))
        # Incoming legs are crossed to outgoing. Relative sign of [65] follows from
        # multiplying both spinors of each incoming momentum by i.
        u1,u2,u3=(ang(l,s) for l in (l1,l2,l3))
        v1,v2,v3=(sq(l,r) for l in (l1,l2,l3))
        amp_m=h*W/(X*Y*sq(l2,l3))*(-u2*u3*sq(r,s)*a1+W*u2*v2*a2+W*u3*v3*a3)
        amp_p=h*(sq(l1,l3)*u1*v1*b1/(X*W)+sq(l2,l3)*u2*v2*b2/(X*Y)
                 +sq(l2,l3)*u2*v1*b3/(X*W))
        v+=abs(amp_p)**2/4
        mixed+=abs(amp_m)**2/4
    return v,mixed


def rational_test(z,t):
    poles,P,Q=gp.rational_ode(z)
    y=(1-z)*t/(1-z*t)
    x=z*t*(1-t)/(1-z*t)
    w=1-t
    f=[m.log(h) for h in (x,y,w)]+[ag.box(*args) for args in ((x,y,w),(y,w,x),(w,x,y))]
    F=[m.fprod(f[i] for i in mon) for mon in gp.BASIS]
    v=0
    for i,row in enumerate(P):
        for (a,n),c in row.items():
            p=poles[a] if a>=0 else 0
            v+=c*n*(t-p)**(n-1)*F[i]
            for j,k,b,o in gp.A:
                if i==j:
                    v+=c*(t-p)**n*o/(t-poles[b])*F[k]
    v+=sum(Q[a][i]*F[i]/(t-b) for a,b in enumerate(poles) for i in range(len(F)))
    return abs(v-t**2*(1-t)**2/(16*(1-z*t)**3)*ag.H(x,y,w))


def checks():
    m.mp.dps=52
    x,y=m.mpf('.137'),m.mpf('.342')
    w=1-x-y
    points=list(itertools.permutations((x,y,w)))
    spins=[spinors(*p) for p in points]
    extra={
        'spinor_6axes_vs_H+++_max_abs':str(max(abs(s[0]-2) for s in spins)),
        'spinor_6axes_vs_H+--_max_abs':str(max(abs(s[1]-ag.single(*p)) for p,s in zip(points,spins))),
        'permutation_H_max_abs':str(max(abs(ag.H(*p)-ag.H(x,y,w)) for p in points)),
        'differentiated_GPL_vs_original_max_abs':str(max(rational_test(m.mpf(a),m.mpf(b)) for a,b in [('.5','.17'),('.81','.29'),('.23','.49')])),
        'charge_factor_nc3_nf5':str(ag.singlet_factor()),
        'dalitz_reference':str(ag.reference()),
        'collinear_probe':{str(e):str(ag.protected_h(m.mpf(10)**(-e),y,1-y-m.mpf(10)**(-e))) for e in (2,4,6,8,10,12)}
    }
    print(extra,flush=True)
    assert all(m.mpf(v)<m.mpf('1e-39') for k,v in extra.items() if 'max_abs' in k)
    (RESULTS/'amplitude_checks.json').write_text(json.dumps(extra,indent=2))


def angles():
    m.mp.dps=42
    rows=[]
    for z in ['.01','.05','.1','.25','.5','.75','.9','.95','.99']:
        h=gp.stripped(z,31)
        l=gp.stripped(z,14)
        p=ag.direct(z,52)
        v=ag.direct(z,104)
        row=dict(z=z,ggg_stripped=m.nstr(h,32),ggg_Nc3_nf5=m.nstr(h*ag.singlet_factor(),32),
                 all_plus_stripped=m.nstr(ag.all_plus(z),32),GPL_repeat_error=m.nstr(abs(h-l),5),
                 quadrature104=m.nstr(v,32),quadrature104_abs_error=m.nstr(abs(h-v),5),
                 quadrature_repeat_error=m.nstr(abs(p-v),5),statistical_error=None)
        rows.append(row)
        print(row,flush=True)
        (RESULTS/'amplitude_ggg.json').write_text(json.dumps(rows,indent=2))
    assert max(m.mpf(r['quadrature104_abs_error']) for r in rows)<m.mpf('1e-19')


def moments():
    m.mp.dps=29
    out={}
    for n in [12,24,36,50]:
        d=ag.dalitz(n)
        d['inclusive_error']=abs(d['inclusive']-ag.reference())
        d['all_plus_inclusive_error']=abs(d['all_plus_inclusive']-m.mpf(1)/24)
        print(n,d,flush=True)
        out[n]={k:str(v) for k,v in d.items()}
        (RESULTS/'amplitude_dalitz.json').write_text(json.dumps(out,indent=2))
    assert d['inclusive_error']<m.mpf('1e-16')


if __name__=='__main__':
    import sys
    checks()
    if '--angles' in sys.argv:angles()
    if '--moments' in sys.argv:moments()

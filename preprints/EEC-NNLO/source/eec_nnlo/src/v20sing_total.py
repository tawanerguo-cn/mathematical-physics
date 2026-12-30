"""One interface to the vector singlet in d sigma/dz, divided by Born,
a_s^3 and kappa. Each cut is used exactly once in the local recoil scheme.

Use evaluate(z, level=3). A level selects the truncations of three numerical
sequences (Bqg, F and R_P). The other terms use GPL and elliptic iterated-integral transport.
No interpolation in z. Matching archived terms can be disabled explicitly.
"""
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import math,json,csv,sys,time
from mpmath import mp

ROOT=Path(__file__).resolve().parents[1]
RESULT=ROOT/'results'
def angle(z):
    h=Fraction(str(z))
    if not 0<h<1:raise ValueError('singlet requires an open angle')
    return h
def key(h):return str(h).replace('/','_')
def controls(level):
    if not isinstance(level,int)or level<1:raise ValueError('level >= 1')
    return dict(Bqg_order=12*(1<<(level-1))if level<4 else 48+8*(level-3),
                Bqq_order=64+8*max(0,level-3),Bgg_order=116+8*max(0,level-3),
                GP_order=64+8*max(0,level-3),F_level=level)
def read(name):return json.loads((RESULT/name).read_text(encoding='utf-8'))
def archive_name(h):
    return {Fraction(1,2):'0_5',Fraction(37,100):'0_37',Fraction(3,4):'0_75'}.get(h)
@lru_cache(None)
def three(h,use_archive=True):
    if use_archive:
        for r in csv.DictReader((RESULT/'singlet.csv').read_text(encoding='utf-8').splitlines()):
            if angle(r['z'])==h:return dict(ggg=float(r['ggg']),qqg=float(r['qqg'])),'singlet.csv:ggg,qqg'
        for z,r in read('v20sing_all.json')['points'].items():
            if angle(z)==h:return r['vv'],'v20sing_all.json:vv'
    from amplitude_gpl import stripped as ggg
    from amplitude_qqg import stripped as qqg
    with mp.workdps(48):
        s=mp.nstr(mp.mpf(h.numerator)/h.denominator,45)
    return dict(ggg=float(ggg(s)),qqg=float(qqg(s))),'direct GPL'
@lru_cache(None)
def gp(h,n,use_archive=True):
    if use_archive:
        for z,r in read('v20sing_gsummary.json')['values'].items():
            if angle(z)==h and n<=64:return float(r['GP']),'v20sing_gsummary.json:GP'
        f='v20sing_GP_'+key(h)+'.json'
        if (RESULT/f).exists():
            row=read(f)
            assert angle(row['z'])==h
            if row['order']>=n:return float(row['real']),f
    from v20sing_gsolve import stripped_GP
    x=stripped_GP(h,n=n,dps=n+38)
    return float(x.real),'direct GPL'
@lru_cache(None)
def fixed_box(h,nq,ng,use_archive):
    from v20sing_box import other
    return other(h,nq,ng)
def box(h,conf,use_archive=True):
    n=conf['Bqg_order']
    if use_archive and (tag:=archive_name(h)):
        name='v20sing_box_'+tag+'.json'
        a=read(name)
        assert angle(a['z'])==h
        for r in a['steps']:
            if r['kind']=='fejer' and r['n']==n:
                return dict(Bqq=float(a['Bqq']),Bqg=float(r['sum']),Bgg=float(a['Bgg'])),name
    from v20sing_mix_series import evaluate as mixed
    b,g=fixed_box(h,conf['Bqq_order'],conf['Bgg_order'],use_archive)
    u=mixed(float(h),n,'fejer')
    return dict(Bqq=b,Bqg=u['sum'],Bgg=g),'direct'
def fermion(h,level,use_archive=True):
    name='v20sing_fseries_'+key(h)+'.json'
    if use_archive and (RESULT/name).exists():
        a=read(name)
        assert angle(a['z'])==h
        for row in a['steps']:
            if row['kind']=='fejer'and row['level']==level:
                return row,name
    import v20sing_fseries as ff
    return ff.evaluate(h,ff.level_orders(level)),'direct F moments'
def nonreal(z,level=3,*,use_archive=True):
    """All terms except the locally subtracted five-particle remainder."""
    h=angle(z);conf=controls(level)
    v,sv=three(h,use_archive)
    b,sb=box(h,conf,use_archive)
    g,sg=gp(h,conf['GP_order'],use_archive)
    f,sf=fermion(h,level,use_archive)
    ref=dict(z=str(h),level=level,**v,**b,box=math.fsum(b.values()),F_same=float(f['same']),
             F_cross=float(f['cross']),F=float(f['total']),GP=g,
             F_orders=list(f['n']),F_phase_error=float(f['phase_error']),Bqg_order=conf['Bqg_order'],
             sources=dict(three=sv,box=sb,F=sf,GP=sg))
    ref['nonreal']=math.fsum([ref[k]for k in ('ggg','qqg','box','F','GP')])
    return ref

def assemble(ref,rr):
    """Use R_P in the local scheme; rr already includes multiplicities and /64."""
    w=[float(rr[k])for k in ('same','cross','qg')]
    total=math.fsum(w)
    if not math.isclose(total,float(rr['total']),rel_tol=2e-12,abs_tol=2e-14):
        raise ValueError('the remainder must include each local channel once')
    s=math.fsum([ref['nonreal'],*w])
    if not math.isfinite(s):raise ArithmeticError('nonfinite singlet')
    return dict(**ref,RR_same=w[0],RR_cross=w[1],RR_qg=w[2],RR=total,S=s,total=s,
                SU3_nf5=s*40/99,normalization='Born dz; S=total stripped of (alpha_s/(2pi))^3 and kappa; SU3_nf5=40 S/99')
def from_estimate(ref,rr,source='v20srr.estimate'):
    if not math.isclose(float(angle(ref['z'])),float(angle(rr['z'])),rel_tol=0.,abs_tol=0.):
        raise ValueError('angle mismatch in R_P')
    x=assemble(ref,rr['mean'])
    x['sources']=dict(x['sources'],RR=source)
    x['rr_sampling_se']=rr['se']['total']
    x['rr_half_difference']=x['RR']-rr['half']['total']
    x['rr_controls']={k:rr[k]for k in ('m','radial','rep','seed')}
    x['rr_phase_error']=rr['phase']-rr['phase_exact']
    return x
def evaluate(z,level=3,*,rr_level=None,use_archive=True):
    """Evaluate every cut, returning S and total (equal, both stripped of kappa).
    The R_P evaluator reports finite estimates. Use the adjacent levels and
    its separate uncertainty diagnostics, not the float print precision."""
    import v20srr
    g=level if rr_level is None else rr_level
    if g not in range(1,7):raise ValueError('RR level must be an integer in 1..6')
    ref=nonreal(z,level,use_archive=use_archive)
    rr=v20srr.estimate(float(angle(z)),m=10+2*g,n=16+8*g,rep=4)
    x=from_estimate(ref,rr)
    x['rr_level']=g
    return x
def published(z):
    """Higher-statistics reference from the strictly matching saved angle."""
    h=angle(z)
    for s,row in read('v20sing_total.json')['points'].items():
        if angle(s)==h:return row['high']
    raise KeyError('no saved result for this angle; use evaluate(z)')

def moment(z,index=0,*,use_archive=True):
    """One finite analytic block with the five-axis R_P series and no Sobol.
    This is NOT an accurate numerical estimate at small index. The only
    certified input interval is for the finite RR block at fixed index."""
    if not isinstance(index,int)or index<0:raise ValueError('index >= 0 required')
    h=angle(z)
    name='v20sing_rrmom5_'+key(h)+'.json'
    fixed=controls(3)
    fixed['Bqg_order']=12*(1<<index)
    v,sv=three(h,use_archive)
    b,sb=box(h,fixed,use_archive)
    g,sg=gp(h,fixed['GP_order'],use_archive)
    f,sf=fermion(h,(2<<index)-1,use_archive)
    rr=None
    if use_archive and (RESULT/name).exists():
        for r in read(name)['rows']:
            if angle(r['z'])==h and r['level']==index:rr=r
    if rr is None:
        from v20sing_rrmom5 import exact
        rr=exact(h,index)
        name='direct five-shape Abel moments'
    vals=rr['values']
    from flint import arb,ctx
    with ctx.workdps(78):
        ray={k:float(arb(vals[k]).mid())for k in ('same','cross','qg','total')}
    fixedpart=math.fsum([*v.values(),*b.values(),g,f['total']])
    val=math.fsum([fixedpart,ray['total']])
    return dict(z=str(h),index=index,**v,**b,F=f['total'],GP=g,nonreal=fixedpart,
                RR=ray['total'],RR_finite_intervals=vals,S=val,total=val,SU3_nf5=40*val/99,
                Bqg_order=fixed['Bqg_order'],F_orders=list(f['n']),shape_count=rr['count'],
                sources=dict(three=sv,box=sb,F=sf,GP=sg,RR=name),
                warning='Finite analytic block only. At small index the five-body outer moments oscillate strongly.')
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('z')
    p.add_argument('--level',type=int,default=3)
    p.add_argument('--rr-level',type=int)
    p.add_argument('--recompute',action='store_true')
    p.add_argument('--without-rr',action='store_true')
    p.add_argument('--moment',type=int)
    p.add_argument('--published',action='store_true')
    a=p.parse_args()
    if a.moment is not None:x=moment(a.z,a.moment,use_archive=not a.recompute)
    elif a.published:x=published(a.z)
    elif a.without_rr:x=nonreal(a.z,a.level,use_archive=not a.recompute)
    else:x=evaluate(a.z,a.level,rr_level=a.rr_level,use_archive=not a.recompute)
    print(json.dumps(x,indent=1,allow_nan=False))

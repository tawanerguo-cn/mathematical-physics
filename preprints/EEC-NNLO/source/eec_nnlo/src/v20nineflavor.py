"""Reassemble FFf twice from the analytic moment tables. Recompute Fff Arb balls.
No run updates staged v20ab inputs or any other branch's results.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(930)

from math import fsum,isclose,nextafter,inf
import json
from pathlib import Path
from flint import arb,ctx
from mpmath import mp
import v20ab_any as ab
from v20ab_reangle import correction,getps,ppad
from v20hardff import enclose
from eec import Cff
res=Path(__file__).resolve().parents[1]/'results'
angles=(.01,.05,.1,.25,.5,.75,.9,.95,.99)

def table(z,stage):
    if z==.5:
        T=ab.read(res/'v20ab_half.json')
        B='primary_alt'if stage==1 else 'primary_nu_minus4_to_zero'
        M='PS_alt'if stage==1 else 'PS_nu_minus3_to_zero'
        A='SS_alt'if stage==1 else 'SS_low_high'
        P=T[B][1:];Y=T[M];S=fsum(T[A])
        K=T['known_except_real'];poles=T['expected_poles']
    else:
        # components(save=False) checks the baseline chart inventory as well.
        k=ab.components(z,save=False)
        assert k['other']['cached']
        P=ab.read(ppad.path(z,min(stage,2)))['charts']
        assert len(P)==36 and [r['i']for r in P]==list(range(36))
        H=getps(z,True,stage)+getps(z,False,stage)
        assert [r['i']for r in H]==list(range(134))
        if stage==3 and z in (.95,.99):assert correction(z,'psr',3).exists()
        D=ab.read(ab.ssfile(z,0))['charts']
        for i in range(1,stage+1):
            p=correction(z,'ss',i)
            if p.exists():
                for r in ab.read(p)['charts']:D[r['i']+14*r['high']]=r
        assert [r['i']+14*r['high']for r in D]==list(range(40))
        P,Y=([fsum(r['series'][j]for r in H0)for j in range(4)]for H0 in (P,H))
        S=fsum(r['value']for r in D)
        K=k['known'];poles=k['expected']
    drift=[u+v-w for u,v,w in zip(P,Y,poles)]
    return dict(PP=P[-1],PS=Y[-1],SS=S,known=K,total=((P[-1]+Y[-1])+S)+K,
                pole_errors=drift,max_abs_pole_error=max(map(abs,drift)))

def abelian(z,ref):
    U,V=table(z,1),table(z,3)
    v=ab.evaluate(z)
    for x,y in ((U['total'],v['prior_map']),(V['total'],v['FFf']),
                (V['total']-U['total'],v['difference'])):
        assert isclose(x,y,abs_tol=1.e-11,rel_tol=2.e-15),(z,x,y)
    assert max(abs(x-y)for x,y in zip(V['pole_errors'],v['pole_error']))<1.e-10
    a=ref.get(str(z),{}).get('Born',{}).get('stripped',{}).get('FFf')
    if a is not None:assert a==v.get('initial',v['FFf'])
    return dict(z=z,total=v['FFf'],low=U['total'],abs_delta=abs(v['FFf']-U['total']),
        sum_abs_block_changes=fsum(abs(U[k]-V[k])for k in ('PP','PS','SS')),
        max_abs_pole_error=V['max_abs_pole_error'],original_three=a,
        shift_from_original=None if a is None else v['FFf']-a,
        low_parts=U,high_parts=V)

def upper(x):
    return nextafter(float(x.abs_upper()),inf)

def bubble(z,ref):
    s=str(z)
    with ctx.workdps(135),mp.workdps(105):
        A,B=(enclose(s,digits=d,details=True)for d in (22,48))
        for label in ('H3','H4','H5','total'):
            assert B[label].overlaps(A[label])
        x=B['total']
        assert x.overlaps(B['H3']+B['H4']) and B['H5'].is_zero()
        assert x.rad()<arb('1e-48')
        ball=x.str(82)
        assert arb(ball).contains(x)
        string=x.mid().str(56,radius=False)
        total=float(x)
        check=Cff(s,digits=43)
        gap=abs(check-mp.mpf(x.mid()))
        assert gap<mp.mpf('1e-39'),(s,gap)
        a=ref.get(s,{}).get('Born',{}).get('stripped',{}).get('Fff')
        if a is not None:assert isclose(total,a,rel_tol=1.e-14)
        return dict(z=z,total=total,abs_error_bound=upper(arb(ball)-arb(total)),
                    decimal=string,abs_decimal_error_bound=upper(arb(ball)-arb(string)),
                    ball=ball,low_ball=A['total'].str(65),abs_delta=upper(x.mid()-A['total'].mid()),
                    workdigits=[A['workdigits'],B['workdigits']],
                    original_three=a,shift_from_original=None if a is None else total-a,
                    old_formula_abs_gap=mp.nstr(gap,8))

def run():
    ctx.threads=1
    old=ab.read(res/'v20threepoints.json')['points']
    X=[];Y=[]
    for z in angles:
        x=abelian(z,old);y=bubble(z,old)
        X.append(x);Y.append(y)
        print(z,x['total'],x['abs_delta'],y['total'],y['abs_decimal_error_bound'],flush=True)
    out=dict(FFf=X,Fff=Y,
        normalization='Open dz at mu=Q, Born denominator. Strip (alpha_s/(2*pi))^3 and respectively C_F^2 T_F n_f, C_F(T_F n_f)^2.',
        reliability={
          'FFf':'Reassembled from saved analytic chart moments, stage 1 vs stage 3 (alternative vs central at 1/2), cross-checked against v20ab_any.evaluate. Some charts and known terms are shared. abs_delta and pole errors are diagnostics only. No rigorous error bound. Endpoints 0.01 and 0.99 have the largest map dependence. The old three-point file uses the baseline at 0.25 and 0.75.',
          'Fff':'Fresh v20hardff.enclose evaluations at digits=22,48. ball encloses the exact value at decimal z. abs_error_bound applies to binary64 total and abs_decimal_error_bound to decimal. abs_delta compares midpoints, not a certification. The comparison at 43 digits uses eec.Cff with a different assembly of the same underlying functions.'})
    (res/'v20nine_flavor.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return out
if __name__=='__main__':run()



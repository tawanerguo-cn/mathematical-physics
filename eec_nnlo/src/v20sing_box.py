"""Combined all-angle scalar box cut, stripped of a^3 kappa.
The mixed orbit uses rational azimuthal projection and an outer Fejer
moment series. Its numerical errors are empirical, not certified tails."""
from v20sing_mix_series import evaluate,ROOT,time,json
from fractions import Fraction
import sys

def other(z,bqq_order=62,bgg_order=116):
    from v20sing_bsolve import stripped_Bqq
    from si3gpl import solve
    h=Fraction(str(z))
    a=stripped_Bqq(h,bqq_order,max(92,bqq_order+34))
    b=solve(str(h),bgg_order,max(84,bgg_order//2+32))
    return float(a.real),float(b)

def stripped_box(z,n=48,bqq_order=62,bgg_order=116):
    h=Fraction(str(z))
    if not 0<h<1:raise ValueError('open angle')
    q,g=other(h,bqq_order,bgg_order)
    m=evaluate(float(h),n,'fejer')['sum']
    return dict(Bqq=q,Bqg=m,Bgg=g,B=q+m+g)

def record(h,archive):
    from si3gpl import solve
    a=json.loads((ROOT/'results'/archive).read_text(encoding='utf-8'))
    assert Fraction(a['z'])==Fraction(h)
    g=solve(h,112,90)
    val=float(a['real'].strip('[').split()[0])
    out=dict(z=h,Bqq=val,Bqq_source=archive,Bgg=float(g),Bgg_order=112,
             convention='Born dz, a^3 kappa stripped. Mixed Bqg includes factor 4.',
             steps=[])
    name='v20sing_box_'+h.replace('.','_')+'.json'
    for kind,n in [('fejer',6),('fejer',12),('fejer',24),('legendre',32),('fejer',48)]:
        row=evaluate(float(h),n,kind,report=True)
        row['box']=val+float(g)+row['sum']
        out['steps'].append(row)
        (ROOT/'results'/name).write_text(json.dumps(out,indent=1,allow_nan=False)+chr(10),encoding='utf-8')
    return out

if __name__=='__main__':
    src={'0.5':'v20sing_Bqq_1_2_74_-1.json','0.37':'v20sing_Bqq_37_100_59_1.json','0.75':'v20sing_Bqq_3_4_api.json'}
    for h in (sys.argv[1:] or src):record(h,src[h])

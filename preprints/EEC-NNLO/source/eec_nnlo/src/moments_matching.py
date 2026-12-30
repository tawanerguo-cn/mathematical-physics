"""N=3 moment constraint on unresolved small-angle matching coefficients."""
from pathlib import Path
import json
import sympy as s
from endpoints import CF,CA,F,_read
ROOT=Path(__file__).resolve().parents[1]
def matching():
    dmz={k:_read(v) for k,v in json.loads((ROOT/'data/endpoints_dmz.json').read_text()).items()}
    emv=_read(json.loads((ROOT/'data/endpoints_emv.json').read_text())['v0'][3])
    v=s.sympify(json.loads((ROOT/'results/moments_v0.json').read_text())['leading_nf'][2]['delta'])
    L,h=s.symbols('L h')
    j1=dmz['J_g_1']+L*(dmz['gTqg0']+dmz['gTgg0'])
    j2=dmz['J_g_2']+(dmz['gTqg1']+dmz['gTgg1']+j1*(dmz['gTgg0']-dmz['b_0'])).integrate(L)
    jet=s.expand(j2).coeff(F,2)
    H=sum(a*(-2/(h+i)**2-(s.digamma(1+h+i)+s.EulerGamma)/(h+i))for i,a in enumerate([2,-2,1],2))
    moments=[s.expand(s.expand_func(H.diff(h,k).subs(h,0))) for k in (0,1,2)]
    assert s.expand(moments[0]*CF-dmz['heeg1'])==s.expand(moments[1]*CF-dmz['dheeg1'])==0
    mixed=sum(jet.coeff(L,k)*2**k*b for k,b in enumerate(moments)).expand()
    assert s.expand(mixed/8-emv.coeff(CF).coeff(F,2))==0
    third=s.expand(8*v-mixed)
    return dict(Hg1_log_moments_over_CF=moments,Jg2_F2=jet,lower_order_products=mixed,
                Hq3_plus_Hg3_plus_half_Jq3=third,EMV_8hg_8hq_4jq=s.expand(third/8))
if __name__=='__main__':
    obj=matching()
    print(obj)
    (ROOT/'results/moments_matching.json').write_text(json.dumps(obj,default=str,indent=2))

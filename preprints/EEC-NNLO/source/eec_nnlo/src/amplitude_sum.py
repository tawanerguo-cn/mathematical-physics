"""Singlet cut bookkeeping at a³ with the 2+3-particle EEC contact terms."""
from pathlib import Path
import json
import sympy as s
from endpoints import S,v1,total,m2,small,back
ROOT=Path(__file__).resolve().parents[1]
def read(name):
    return json.loads((ROOT/'results'/name).read_text())
def build():
    raw=read('amplitude_inclusive_poles.json')['singlet_per_cut']
    terms={k:s.sympify(v,locals={'zeta3':s.zeta(3),'zeta5':s.zeta(5)}) for k,v in raw.items()}
    q=read('amplitude_qqg_contact.json')
    g=read('moments_ggg.json')
    def inc(*multiplicities):
        return s.expand(sum(expr for k,expr in terms.items() if int(k[5]) in multiplicities))
    I2,I3,I45=inc(2),inc(3),inc(4,5)
    c3=s.sympify(q['self']['expression'])+s.sympify(g['self_contact']['exact'])
    c23=s.expand(I2/2+c3)
    assert s.expand(I3-s.sympify(q['inclusive']['expression'])-s.sympify(g['inclusive']['exact']))==0
    assert s.expand(total(3).coeff(S)-I2-I3-I45)==0
    assert not any(s.expand(x).coeff(S) for x in [*small(),*back()])
    assert s.expand(v1().coeff(S)-I2/2)==0
    assert s.expand(m2().coeff(S)-(I3+I45)/2)==0
    vals={'two_body_delta0':I2/2,'two_body_delta1':I2/2,'three_body_delta0':c3,
          'two_plus_three_delta0':c23,'three_body_open':I3-c3,
          'four_plus_five_inclusive':I45,'four_plus_five_z_moment_from_sum_rule':I45/2,
          'three_body_z_moment_from_sum_rule':I3/2,
          'all_open_z_moment_from_sum_rule':(I3+I45)/2,'all_inclusive':I2+I3+I45}
    return {'normalization':'κ stripped vector singlet, a³ coefficient, Born normalization',
            'four_plus_five_delta0':None,'all_delta0':None,
            'finite':{k:{'exact':str(s.expand(v)),'decimal':str(v.evalf(35))} for k,v in vals.items()}}
if __name__=='__main__':
    ans=build()
    print(json.dumps(ans,indent=2))
    (ROOT/'results'/'amplitude_sum.json').write_text(json.dumps(ans,indent=2)+'\n')

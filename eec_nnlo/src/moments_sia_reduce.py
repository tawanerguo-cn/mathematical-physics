"""Exact reduction of the N=2,3 projections through weight six."""
import json
from moments_euler import generate,ROOT
import sympy as s
from endpoints import CF,CA,F,S,total
targets=dict(S=S,ff=CF*F**2,A=CF,Bf=CF*F,BFF=CF**2,BFA=CF*CA,FFF=CF**3,FFA=CF**2*CA,FAA=CF*CA**2,FFf=CF**2*F,FAf=CF*CA*F)
def run():
    known={(-1,):s.log(2)}
    for i in range(2,7):generate(i,known)
    repl={s.Symbol('G'+''.join('M' if e==-1 else str(e) for e in w)):c for w,c in known.items()}
    src=json.loads((ROOT/'results/moments_sia.json').read_text())
    data={}
    for key,t in src.items():
        n=3 if key=='S' else s.Poly(targets[key],CF,CA,F).total_degree()
        rate=total(n).coeff(targets[key])*2**(n-1)
        mom={k:s.expand(s.sympify(row['exact']).xreplace(repl)) for k,row in t.items()}
        er=s.expand(mom['1']-rate)
        print(key,'N=2 residual',er,'N=3',mom['2'],flush=True)
        assert er==0 and not mom['2'].free_symbols
        if n<3:
            from endpoints import _read
            dmz=json.loads((ROOT/'data/endpoints_dmz.json').read_text())
            low=(_read(dmz[f'heeq{n}'])+_read(dmz[f'heeg{n}'])).expand().coeff(targets[key])
            assert s.expand(mom['2']-low)==0
        data[key]=dict(exact=str(mom['2']),residual=str(er))
    (ROOT/'results/moments_sia_reduced.json').write_text(json.dumps(data,indent=2))
if __name__=='__main__':run()

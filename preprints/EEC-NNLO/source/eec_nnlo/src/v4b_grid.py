"""Direct gg Laurent projection, independent mesh tests and comparison to matching."""
from pathlib import Path
from v4b_tree import ROOT
import subprocess,json
import math
BIN=ROOT/'build/v4b_gg'
def build(extended=False):
    from v4b_codegen import build as hpp
    hpp()
    BIN.parent.mkdir(exist_ok=True)
    cmd=['c++','-O3','-std=c++17','-march=native']
    if extended:cmd+=['-DEXTENDED']
    subprocess.run(cmd+[str(ROOT/'src/v4b_gg.cpp'),'-o',str(BIN)],check=True)
def gg(z,n=20,d=-3,tiny='1e-15'):
    if not 0<float(z)<1 or n<1 or d not in (-4,-3,-2,1,2,3,4):raise ValueError
    vals=list(map(float,subprocess.check_output([BIN,str(z),str(n),str(d),str(tiny)]).split()))
    assert all(map(math.isfinite,vals)) and len(vals)==8
    return [vals[:4],vals[4:]]
def diff(x,y):
    return [[a-float(b) for a,b in zip(p,q)] for p,q in zip(x,y)]
def main(extra_only=False):
    build()
    R=ROOT/'results'
    ref=json.loads((R/'v4b_match.json').read_text())['points']
    out=dict(columns=['eps^-2','eps^-1','eps^0','eps^1'],colors=['ggFF','ggFA'],
             normalization='a^2 dSigma_Born^-1, open dz, mu=Q. Direct four-body CDR integration.',
             mesh='tensor Gauss-Legendre with smoothstep order 3 for X,Y, powers 3 and 4 for beta,r. tiny=1e-15 unless indicated. Differences are diagnostic only.',
             points={})
    if extra_only:out=json.loads((R/'v4b_gg.json').read_text())
    for z in (('.01','.05','.95','.99') if extra_only else ('.5','.25','.75','.1','.9','.01','.05','.95','.99')):
        case=out['points'][z]={}
        for n in (14,20,28):
            val=gg(z,n)
            print(z,n,val,flush=True)
            case['n'+str(n)]=val
        case['high_minus_middle']=diff(val,case['n20'])
        case['high_minus_matching']=diff(val,ref[z]['gg'])
        case['tiny_1e-13_minus_1e-15_n14']=diff(gg(z,14,-3,'1e-13'),case['n14'])
    (R/'v4b_gg.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()

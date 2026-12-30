"""s34 single-scale branch, direct four-body projection through eps^0.
Pair labels PP,SS,PS. No other loop or UV insertion is included.
"""
from v4b_tree import ROOT
from v4b_branch import generate
import json,math,subprocess
from fractions import Fraction
BIN=ROOT/'build/v4b_loop'
R=ROOT/'results'
def build(extended=False):
    cert=generate()
    BIN.parent.mkdir(exist_ok=True)
    cmd=['c++','-O3','-std=c++17','-march=native']
    if extended:cmd+=['-DEXTENDED']
    subprocess.run(cmd+[str(ROOT/'src/v4b_loop.cpp'),'-o',str(BIN)],check=True)
    return cert

def div(num,den):
    a=[]
    for i in range(5):
        v=num[i] if i<len(num) else 0
        v-=sum(c*b for b,c in zip(reversed(a),den[1:]))
        a.append(Fraction(v,den[0]))
    return a
# eps times the rational functions multiplying I2*T_W or I2*T_Y.
CW=div([-9,18,-4],[12,-8])
CY=div([-4,6],[8])
CF=div([0,0,-2],[3,-5,2])
def combine(x,y):
    W,Y=x[:5],x[5:]
    return [sum(float(q)*v for q,v in zip(y[0],W[k::-1]))+
            sum(float(q)*v for q,v in zip(y[1],Y[k::-1])) for k in range(5)]
def coeff(z,n=20,d=-3,tiny='1e-15'):
    if not 0<float(z)<1 or n<1 or d not in (-4,-3,-2,1,2,3,4):raise ValueError
    rows=[list(map(float,w.split())) for w in subprocess.check_output([BIN,str(z),str(n),str(d),str(tiny)]).splitlines()]
    assert all(len(r)==10 and all(map(math.isfinite,r)) for r in rows) and len(rows)==3
    out={}
    for k,row in zip(('PP','SS','PS','all'),rows+[list(map(sum,zip(*rows)))]):
        out[k]=dict(W=row[:5],Y=row[5:],FAA=combine(row,(CW,CY)),FAf=combine(row,(CF,[])))
    return out
def main():
    cert=build()
    ref=json.loads((R/'ca3_laurent.json').read_text())['points']
    out=dict(note='Bare single-scale s34 branch. CDR, MSbar mu=Q, a^3 dz, Born. FAA is a gauge-dependent part, FAf equals the already calculated ca3 contribution. Do not add FAf twice. W,Y columns eps^(-2,-1,0,1,2) strip one explicit bubble 1/eps and rational coefficients. FAA,FAf columns eps^(-4,-3,-2,-1,0). PP=12,SS=34,PS=mixed sum.',
             powers=cert,eps_times_coefficients={k:list(map(str,y)) for k,y in [('W_A',CW),('Y_A',CY),('W_f',CF)]},
             mesh='Per-axis Gauss-Legendre, quintic X,Y, cubic beta, quartic r. Boundary proxy 1e-15. Mesh changes are not certified errors.',
             points={})
    for z in ('.5','.25','.75','.1','.9','.01','.05','.95','.99'):
        w=out['points'][z]={}
        for n in (14,20,28):
            a=coeff(z,n)
            print(z,n,a['all']['FAA'],a['all']['FAf'][-2:],flush=True)
            w['n'+str(n)]=a
        w['change_28_minus_20']={k:[x-y for x,y in zip(a['all'][k],w['n20']['all'][k])] for k in ('FAA','FAf')}
        w['FAf_minus_ca3']=[x-float(y) for x,y in zip(a['all']['FAf'][-2:],ref[str(float(z))])]
        u=coeff(z,14,-3,'1e-13')
        w['tiny_change_n14_FAA']=[x-y for x,y in zip(u['all']['FAA'],w['n14']['all']['FAA'])]
        (R/'v4b_loop.json').write_text(json.dumps(out,indent=2)+'\n')
    dense={z:coeff(z,36) for z in ('.5','.99')}
    (R/'v4b_dense.json').write_text(json.dumps(dict(order=36,points=dense),indent=2)+'\n')
if __name__=='__main__':main()

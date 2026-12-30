"""Combine independent gg and four-quark cuts and the associated MSbar counterterm."""
import csv,json
from v4b_tree import ROOT,uv
from v4b_grid import diff
R=ROOT/'results'
def join(g,d,x):
    return [[t+c*w for t,w in zip(row,x)] for row,c in zip(g,(-2,1))]+[d]
def counterterm(rows):
    return list(zip(*(uv(p) for p in zip(*rows))))
def collect():
    t=json.loads((R/'v4b_gg.json').read_text())['points']
    m=json.loads((R/'v4b_match.json').read_text())['points']
    with (R/'v4f_bare.csv').open() as f:
        v={float(x[0]):list(map(float,x)) for x in list(csv.reader(f))[1:]}
    table={}
    for z in sorted(t,key=float):
        p=v[float(z)]
        d=[0]+p[1:4]
        x=[0,0]+p[7:9]
        gg=t[z]['n28']
        a=join(gg,d,x)
        h=m[z]
        b=[[float(w) for w in y]+[q[-1]] for y,q in zip(h['tree4'],a)]
        table[z]=dict(tree4=b,UV=counterterm(b),direct_check_tree4=a,
            direct_minus_matching=diff(a,h['tree4']),
            finite_UV_shift_gg_n28_minus_n20=[w[-1] for w in counterterm(join(t[z]['high_minus_middle'],[0]*4,[0]*4))])
    obj=dict(notes='Open dz, MSbar mu=Q. tree4 rows (FF,FA,Ff) columns eps^(-2,-1,0,1). Through eps^0 NLO matching, eps^1 direct from v4b_gg n28 and v4f_bare. UV rows (FFF,FFA,FAA,FFf,FAf,Fff), columns eps^(-3,-2,-1,0). UV=-beta0/eps times tree4, beta0=(11 CA-4 f)/3. Mesh shift is diagnostic only, gg contribution only. UV already enters any renormalized RV result.',
             points=table)
    (R/'v4b_uv.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':collect()

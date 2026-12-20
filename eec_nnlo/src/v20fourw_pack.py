"""Aggregate the GPL values and compare with independent lower-pole
identities. Series truncation and continuation are monitored separately
from arithmetic rounding radii."""
from pathlib import Path
from fractions import Fraction
from flint import arb as R,ctx
import json,csv
root=Path(__file__).resolve().parents[1]
res=root/'results'
ctx.dps=60
colors=['FFF','FFA','FAA','FFf','FAf','S']

def data(name):
    return json.loads((res/f'{name}.json').read_text(encoding='utf-8'))
def rows(doc):return [[R(str(x)).mid()for x in row]for row in doc['raw']]
def dump(rows):
    return [[x.mid().str(25,radius=False)for x in row]for row in rows]
def max_abs(a,b):
    return max(float(abs(v-w).upper())for va,wb in zip(a,b)for v,w in zip(va,wb))
def max_rel(a,b):
    return max(float((abs(v-w)/(1+abs(w))).upper())for va,wb in zip(a,b)for v,w in zip(va,wb))
def pack(final=False):
    ctx.dps=60
    tags=['v19insert','v19col','v19extend','v17check_double','v20four']
    tab=[data(s)['points']for s in tags]
    with (res/'singlet_pole_48.csv').open(encoding='utf-8')as f:
        singlet={Fraction(line['z']):-R(line['RR_single_pole'])for line in csv.DictReader(f)}
    def at(s):
        return [next(v for k,v in row.items()if k!='C' and float(k)==float(s))for row in tab]
    out={}
    ratio=[R(1),R(0),R(2).zeta()/2,-R(3).zeta()/3,9*R(4).zeta()/16]
    for s in tab[-1]:
        angle=Fraction(s);tag=f'{angle.numerator}_{angle.denominator}'
        files=[]
        for src in ('finite','fast'):
            files.extend(res.glob(f'v20fourw_{src}_{tag}_*.json'))
        if not files:continue
        candidates=[(f.stem,data(f.stem))for f in sorted(files)]
        # Preserve each independent run. Favor more terms and, on equal
        # order, smaller residual imaginary part after real continuation.
        name,d=max(candidates,key=lambda row:(row[1]['n'],-row[1]['max_imag']))
        W=rows(d)
        g=[[sum(q[j-h]*ratio[h]for h in range(j+1))for j in range(5)]for q in W]
        insert,col,extend,reference,old=at(s)
        def V(T,c,h):return R(T[c][h])if c<5 else R(0)
        R4=[[g[c][j]-V(insert['O'],c,j)-V(col['values'],c,j)
            for j in range(5)]for c in range(6)]
        high=max(float(abs(R4[c][j]).upper())for j in (0,1)for c in range(6))
        direct=[R4[c][2]+V(insert['D'],c,2)+V(col['values'],c,2)+V(extend['values'],c,0)
                  for c in range(6)]
        err=max(float(abs(x-R(y)).upper())for x,y in zip(direct,reference['value']))
        scale=1+float(R(insert['D'][0][0])/2)
        oldrows=rows(old)[:6]
        singlet_abs=float(abs(W[5][3]-singlet[angle]).upper())
        regular_zero=float(max(abs(R4[c][2]).upper()for c in (4,5)))
        others={n:dict(max_abs=max_abs(rows(q),W),max_scaled=max_rel(rows(q),W),
                        max_imag=q['max_imag'])for n,q in candidates if n!=name}
        for f in sorted(res.glob(f'v20fourw_transport_{tag}_*.json')):
            q=data(f.stem)
            if q['max_imag']<1.e-2:
                others[f.stem]=dict(max_abs=max_abs(rows(q),W),max_scaled=max_rel(rows(q),W),max_imag=q['max_imag'])
        out[s]=dict(raw=dump(W),g1W=dump(g),regular=dump([x[2:]for x in R4]),
            source=name,series=d['n'],dps=d['dps'],sign=d['sign'],max_imag=d['max_imag'],
            high_abs=high,high_scaled=high/scale,double_abs=err,double_scaled=err/scale,
            independent_4d_scaled=max_rel(oldrows,W),other_series=others,
            singlet_abs=singlet_abs,regular_zero=regular_zero)
        print(s,name,'high',high,'double',err,'imag',d['max_imag'],'4D',max_rel(oldrows,W),flush=True)
    info=dict(scope='Born CDR b=-epsilon. W as in v20fourw.md. g1W enters RR divided by b^2. regular = b^2 (S-O-P). Finite GPL evaluated by truncated local series. No rigorous error bars.',
        names=colors,raw_powers=[-2,-1,0,1,2],g1W_RR_powers=[-4,-3,-2,-1,0],regular_powers=[0,1,2],
        points=out)
    if final:
        assert len(out)==9
        for key in ('high_scaled','double_scaled','independent_4d_scaled','max_imag','singlet_abs','regular_zero'):
            info[key if key=='max_imag'else 'max_'+key]=max(r[key]for r in out.values())
        assert info['max_high_scaled']<1.e-7 and info['max_double_scaled']<1.e-7
        (res/'v20fourw.json').write_text(json.dumps(info,indent=1)+'\n',encoding='utf-8')
    return info
def regenerate():
    # Regenerate the selected nine values, leaving all previous checks
    # intact. The archived n=42,48,54 comparison runs are optional.
    from v20fourw_fast import run
    for a,b,n,dps in ((1,100,72,68),(1,20,62,68),(1,10,60,68),(1,4,54,68),
                      (1,2,66,68),(3,4,54,68),(9,10,60,68),(19,20,60,74),(99,100,66,84)):
        if not (res/f'v20fourw_fast_{a}_{b}_{n}.json').exists():
            run(n,dps,1,a,b,.43)
if __name__=='__main__':
    import sys
    if '--compute' in sys.argv:regenerate()
    pack(True)

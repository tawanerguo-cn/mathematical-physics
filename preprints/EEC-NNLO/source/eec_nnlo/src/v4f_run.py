"""Bare direct and identical-fermion exchange RV through the finite part."""
from pathlib import Path
import argparse,csv,json,subprocess
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
RES,BUILD,SRC=ROOT/'results',ROOT/'build',ROOT/'src'
GRID=('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99')
def build(component):
    BUILD.mkdir(exist_ok=True)
    dest=BUILD/('v4f_'+component)
    src=SRC/(dest.name+'.cpp')
    if not dest.exists() or max(p.stat().st_mtime for p in [src,SRC/"exch.cpp",SRC/"v4f_poly.hpp",SRC/"v4f_exchange.cpp",SRC/"v4f_direct.cpp"])>dest.stat().st_mtime:
        subprocess.run(['c++','-O3','-std=c++17',str(src),'-o',str(dest)],check=True)
    return str(dest)
def evaluate(component,grid,n,power=5,cache=False):
    if any(not 0<mp.mpf(z)<1 for z in grid):raise ValueError("require 0<z<1")
    path=BUILD/f"v4f_{'d' if component=='direct' else 'x'}{n}.txt"
    if cache and path.exists() and tuple(grid)==GRID and power==5:
        string=path.read_text()
    else:
        st=subprocess.run([build(component),str(n),str(power)],input='\n'.join(map(str,grid))+'\n',text=True,check=True,capture_output=True)
        string=st.stdout
    keys=('PP','PS','SS') if component=='direct' else ('12_14','13','23_34','24')
    d=6 if component=='direct' else 4
    out={}
    for name,line in zip(grid,string.splitlines(),strict=True):
        z,*v=map(mp.mpf,line.split())
        assert abs(z-mp.mpf(name))<mp.mpf('1e-15') and len(v)==d*len(keys) and all(map(mp.isfinite,v))
        out[name]={k:v[j*d:(j+1)*d] for j,k in enumerate(keys)}
        out[name]['sum']=[sum(row) for row in zip(*out[name].values())]
    return out

def check(t,x):
    exc=json.loads((RES/'ex3_cert.json').read_text())['points']
    a=json.loads((RES/'ibp_three.json').read_text())['points']
    b=mp.mpf(2)/3
    result={}
    with (RES/'nf2.csv').open() as f:
        for row in csv.DictReader(f):
            z=row['z']
            A0,A1,A2=map(mp.mpf,a[z]['A_over_CF_eps012'])
            Bf=sum(mp.mpf(row['B_'+p]) for p in ('pp','ps','ss'))
            Cff=mp.mpf(row['Cff'])
            BX,CX=[mp.mpf(exc[z][0][item]['real_center']) for item in ('B','C')]
            t0,t1,t2,v0,v1,v2=t[z]['sum']
            x0,x1,y0,y1=x[z]['sum']
            result[z]={
                 'direct_pole2':v0-b*b*A0,'direct_pole1':v1-b*b*A1+2*b*Bf,
                 'tree_pole1':t0+b*A0,'tree_finite':t1+b*A1-Bf,
                 'Fff_after_ct':v2+2*b*t2+b*b*A2-Cff,
                 'Xf_after_ct':y1+2*b*x1-CX,'X_tree':x0-BX,
                 'X_pole1':y0+2*b*BX}
    return result
def summarize(t,x):
    d=check(t,x)
    return {k:max(abs(u[k]) for u in d.values()) for k in next(iter(d.values()))}
def main(cache=False):
    mp.mp.dps=42
    obj={'scheme':'a=alpha_s/(2 pi), Born, dz, mu=Q, D=4-2 eps, f=TF nf, no coupling CT',
         'direct':['B4_Ff(-1)','B4_Ff(0)','B4_Ff(1)','RV_Fff(-2)','RV_Fff(-1)','RV_Fff(0)'],
         'exchange':['B4_X(0)','B4_X(1)','RV_Xf(-1)','RV_Xf(0)'],
         'X':'CF (CA-2 CF). Bare RV_Xf adds -2 RV_Xf to FFf and +RV_Xf to FAf.',
         'method':'long double, GL per half interval, quintic maps. Differences between grids are not rigorous error bounds.',
         'runs':[]}
    prev=None
    for nd,nx in [(24,24),(40,36),(64,48)]:
        t=evaluate('direct',GRID,nd,cache=cache)
        x=evaluate('exchange',GRID,nx,cache=cache)
        row={'n_direct':nd,'n_exchange':nx,'direct':t,'exchange':x,'max_abs_residual':summarize(t,x)}
        if prev:
            row['max_abs_shift']={k:[max(abs(m[z]['sum'][i]-prev[k][z]['sum'][i]) for z in GRID)
              for i in range(len(m['0.5']['sum']))] for k,m in [('direct',t),('exchange',x)]}
        obj['runs'].append(row)
        print(nd,nx,mp.nstr(row['max_abs_residual'],6),mp.nstr(row.get('max_abs_shift'),6),flush=True)
        prev=row
    obj['residuals']=check(t,x)
    (RES/'v4f_bare.json').write_text(json.dumps(obj,default=lambda v:mp.nstr(v,20),indent=2)+'\n')
    with (RES/'v4f_bare.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['z',*obj['direct'],*obj['exchange']])
        for z in GRID:wr.writerow([z,*[mp.nstr(q,16) for q in t[z]['sum']+x[z]['sum']]])
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--cache',action='store_true',help='use existing local raw build/v4f_[dx]N.txt sample files, if present')
    main(parser.parse_args().cache)

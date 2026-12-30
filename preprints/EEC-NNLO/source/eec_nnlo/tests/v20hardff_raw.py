"""Raw d-dimensional RV and UV vs direct finite integral and v20hardff."""
from pathlib import Path
import json
import csv
import subprocess
import sys
from time import perf_counter
from mpmath import mp
from flint import ctx
from v20hardff import ROOT,read,enclose

BUILD = ROOT/'build/v20hardff'
EXE = BUILD/('quad.exe' if sys.platform=='win32' else 'quad')
Z = (ROOT/'data/nine_z.txt').read_text().split()
CHANNELS = ('PP','PS','SS')

def compile_quad():
    BUILD.mkdir(exist_ok=True,parents=True)
    subprocess.run(['g++','-std=gnu++17','-O3','-fno-math-errno',
                    str(ROOT/'src/v20hardff_quad.cpp'),'-o',str(EXE)],check=True)

def direct(n,raw=False):
    cmd = [str(EXE),str(n),'5']+(['raw'] if raw else [])
    r = subprocess.run(cmd,input='\n'.join(Z)+'\n',text=True,check=True,capture_output=True)
    values = {}
    for z,line in zip(Z,r.stdout.splitlines(),strict=True):
        key,*vec = map(mp.mpf,line.split())
        assert abs(key-mp.mpf(z))<mp.mpf('1e-15')
        assert len(vec)==(18 if raw else 3)
        values[z] = vec
    return values

def load_csv():
    with (ROOT/'results/nf2.csv').open(encoding='utf-8') as f:
        return {r['z']:r for r in csv.DictReader(f)}

def run(n=56,low=36):
    import ibp_three
    import v4f_hpl
    start = perf_counter()
    compile_quad()
    reference = load_csv()
    old = read('v4ledger')['points']
    h3 = read('v20hard')['points']
    raw = direct(n,True)
    print('raw',n,perf_counter()-start,flush=True)
    finite,coarse = direct(n),direct(low)
    print('local',n,low,perf_counter()-start,flush=True)
    data = dict(order='Born dz, a^3 Fff, b=-eps. Columns PP PS SS. All Laurent triples ordered -2,-1,0.',
                n=n,coarse=low,power=5,points={})
    d = mp.mpf(2)/3
    for z in Z:
        exact = enclose(z,23,True)
        def value(x):
            return mp.mpf(x.mid())
        def gap(x,y):
            return max(abs(a-b) for a,b in zip(x,y,strict=True))
        H = [value(x) for x in exact['channels']['H4']]
        # Raw source prints [eps^-1,eps^0,eps^1] tree, then [eps^-2,...] RV.
        # UV_4=+4/(3 eps) tree. Convert eps to b only after multiplication.
        UV,RV,VV,proj,Hraw = [],[],[],[],[]
        for i in range(3):
            t0,t1,t2,r0,r1,r2 = raw[z][6*i:6*i+6]
            u = [2*d*t0,-2*d*t1,2*d*t2]
            r = [r0,-r1,r2]
            # Restore the exact d-dimensional tree and its two derivatives.
            mom = [mp.taylor(lambda eps:ibp_three.tree(z,eps)[j],mp.zero,2) for j in (0,1)] if i==0 else mom
            A = mom[0] if i==0 else [2*v for v in mom[1]] if i==1 else [mp.zero]*3
            vv = [(-1)**k*d*d*a for k,a in enumerate(A)]
            pr = [-x for x in vv]
            pr[2] += (mp.mpf(680)/81-8*mp.pi**2/27)*A[0]
            UV.append(u)
            RV.append(r)
            VV.append(vv)
            proj.append(pr)
            Hraw.append([x+y-t for x,y,t in zip(u,r,pr,strict=True)])
        U,R = ([sum(v) for v in zip(*a)] for a in (UV,RV))
        def convert(row):
            return [(-1)**k*mp.mpf(x) for k,x in enumerate(row[-3:])]
        dev = dict(local_quad=gap(finite[z],H),grid_shift=gap(finite[z],coarse[z]),
                   raw_poleres=max(abs(v) for seq in Hraw for v in seq[:2]),
                   raw_finite=gap([seq[-1] for seq in Hraw],H),
                   local_vs_raw=gap([seq[-1] for seq in Hraw],finite[z]),
                   raw_pp_hpl=gap(raw[z][:6],v4f_hpl.pp_closed(z)),
                   raw_rv_old=gap(R,convert(old[z]['RV_blocks']['Fff'])),
                   raw_uv_old=gap(U,convert(old[z]['UV']['Fff'])),
                   three_gpl=abs(value(exact['H3'])-mp.mpf(h3[z]['total'][5])),
                   total_old=abs(value(exact['total'])-mp.mpf(reference[z]['Cff'])),
                   total_pairs=gap([value(x) for x in exact['channels']['total']],
                                   [mp.mpf(reference[z]['C_'+k.lower()]) for k in CHANNELS]))
        print(z,{k:mp.nstr(v,4) for k,v in dev.items()},flush=True)
        data['points'][z] = dict(H3=value(exact['H3']),H4=value(exact['H4']),H5=0,total=value(exact['total']),
                                 four_channels=H,four_direct=finite[z],four_coarse=coarse[z],
                                 bare_RV=RV,four_UV=UV,three_VV=VV,projected=proj,
                                 bare_minus_projection=Hraw,abs_gap=dev)
    data['max_abs_gap'] = {k:max(v['abs_gap'][k] for v in data['points'].values()) for k in dev}
    return data

if __name__=='__main__':
    with ctx.workdps(75),mp.workdps(60):
        result = run(*map(int,sys.argv[1:]))
        (ROOT/'results/v20hardff_raw.json').write_text(json.dumps(result,indent=2,default=lambda x:mp.nstr(x,38))+'\n',encoding='utf-8')
        print(result['max_abs_gap'])
        dev = result['max_abs_gap']
        assert max(dev[k] for k in ('three_gpl','total_old','total_pairs'))<mp.mpf('1e-22')
        assert max(dev[k] for k in ('raw_poleres','raw_finite','local_vs_raw','local_quad','raw_pp_hpl'))<mp.mpf('1e-5')

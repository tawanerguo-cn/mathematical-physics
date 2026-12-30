"""Read the exact weight-five GPL prefactors, contract, and verify at nine angles."""
import json,gzip,time
from functools import lru_cache
import numpy as np
from amplitude_angle import evaluate,ggg_angle,ROOT,CHANNELS,CD,LD
from amplitude_qqg import PI2,ZETA3

@lru_cache(None)
def load():
    return json.loads(gzip.decompress((ROOT/'results'/'amplitude_angle_coefficients.json.gz').read_bytes()))
@lru_cache(maxsize=2)
def rational(u):
    def poly(coeff):
        res=LD(0)
        for v in reversed(coeff):res=u*res+LD(v)
        return res
    rows=[]
    for (a,b,c,d),n,r,t in load()['coefficients']:
        val=(poly(r)+1j*poly(t))/(n*u**a*(u-1)**b*(u+1)**c*(1+u*u)**d)
        rows.append(val)
    return np.array(rows,dtype=CD)
def exact_rows(u,perm,channel):
    data=load()['channels'][channel]
    d=len(data['basis'])
    rows=data['permutations'][''.join(map(str,perm))]
    Q=np.zeros((5,d),dtype=CD)
    P=np.zeros(d,dtype=CD)
    for row,out in zip(rows,[P,Q[1],Q[2],Q[3]]):
        for i,k,l,j in row:out[i]+=LD(PI2)**k*LD(ZETA3)**l*rational(u)[j]
    Q[4]=Q[3].conj()
    return P,Q
def gpl(z,channel='S'):
    if channel=='ggg':return ggg_angle(z,coefficients=exact_rows)
    return evaluate(z,channel,coefficients=exact_rows)
def run():
    st=time.perf_counter()
    qq=json.loads((ROOT/'results'/'amplitude_qqg_angles.json').read_text())['points']
    gg=json.loads((ROOT/'results'/'amplitude_ggg.json').read_text())
    data=load()
    ans={'distinct_rational_functions':len(data['coefficients']),
         'terms':sum(len(row) for d in data['channels'].values() for p in d['permutations'].values() for row in p),
         'points':{}}
    print('functions',ans['distinct_rational_functions'],'terms',ans['terms'])
    for z,D in qq.items():
        out={}
        for c in [*CHANNELS,'ggg']:
            ref=LD(next(row['ggg_stripped'] for row in gg if LD(row['z'])==LD(z))) if c=='ggg' else LD(D[c]['series'])
            v=gpl(z,c)
            assert abs(v-ref)<LD('1e-5')*(1+abs(ref)),(z,c,v,ref)
            out[c]={'real':str(v.real),'abs_im':str(abs(v.imag)),'abs_gap':str(abs(v-ref))}
        ans['points'][z]=out
        print(z,{k:r['abs_gap'] for k,r in out.items()},time.perf_counter()-st,flush=True)
        (ROOT/'results'/'amplitude_exact_checks.json').write_text(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':run()

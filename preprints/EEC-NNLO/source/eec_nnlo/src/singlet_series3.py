"""Exact regulated coefficient evaluator for all vector singlet cuts.
Do NOT treat a finite row as the cutoff-free physical coefficient.
"""
from phase_mom3 import ROOT,evaluate,read,mp
import json
def load(name):
    path=ROOT/'results'/(name+'.json')
    if not path.exists():raise FileNotFoundError('coefficient has not yet been generated: '+str(path))
    return json.loads(path.read_text())
def row(z,N=1,L=1,J=1,gs=None,dps=85):
    """Block values for a shared set of precomputed indices. Does not add VV or extrapolate."""
    with mp.workdps(dps):
        def val(t):return evaluate(read(t),z)
        def total(d):return mp.fsum(val(t) for t in d.values())
        real=load('srr3_%d%d%d'%(N,L,J))
        box=load('sbox3_%d%d'%(L,J))
        virtual=load('s4v3_common_%d_%d'%(L,J))
        gs=gs or (L,L,J)
        g=load('s4m3_%d_%d_%d'%tuple(gs))
        r={k:total(real[k]) for k in ('real','soft')}
        r['subtracted_RR']=r['real']+r['soft']
        r['Gs']=total(g['coefficients']['sum']) if 'sum' in g['coefficients'] else mp.fsum(total(t) for t in g['coefficients'].values())
        r['F']=total(virtual['coefficients'])
        r.update({'box_'+k:val(t) for k,t in box['rows'].items()})
        return r
def vv(z):
    from amplitude_gpl import stripped as ggg
    from amplitude_qqg import stripped as qqg
    return dict(ggg=ggg(str(z)),qqg=qqg(str(z)))
def gg(z,n=84):
    from si3series import binary,compile,spectrum
    if not binary.is_file():compile()
    return mp.mpf(spectrum(z,n)[-1])
def run():
    rows=[]
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        q=row(z)
        print(z,*[mp.nstr(x,10) for x in q.values()],flush=True)
        rows.append(dict(z=z,components={k:mp.nstr(x,32) for k,x in q.items()}))
    (ROOT/'results/singlet_series3.json').write_text(json.dumps(dict(
       status='Lowest finite coefficients, NO external charge factor, no VV. These do not approximate the zero-regulator answer at low order.',
       mapping='global',indices=dict(N=1,L=1,J=1),rows=rows),indent=2)+'\n')
if __name__=='__main__':run()

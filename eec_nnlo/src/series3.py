"""Stripped CF^2 TF nf at mu=Q. Exact analytic regulated coefficients.
Finite indices do not give physical precision estimates. See primary_series3.md.
"""
import csv
import loc3,nlo,ab_secondary
from poly_rr3 import ROOT,mp,rat,contact,KM,evaluate,read,gen,json

def fields(z,digits=27,cache=True):
    z=str(z)
    with mp.workdps(max(digits+22,mp.dps)):
        z0=mp.mpf(z)
        if not 0<z0<1: raise ValueError('open interval')
        d=loc3.evaluate(z)
        X=None
        if cache and digits<=29:
            info=json.loads((ROOT/'results/ex3_cert.json').read_text())['points']
            match=next((v for k,v in info.items() if mp.mpf(k)==z0),None)
            if match is not None:
                v=min(match,key=lambda q:mp.mpf(q['C']['radius']))['C']
                assert mp.mpf(v['radius'])<mp.power(10,-digits)
                X=mp.mpf(v['real_center'])
        if X is None:
            import ex3_solve
            from flint import ctx
            with ctx.workdps(digits+25):
                ball=ex3_solve.evaluate(z,dps=digits+3)[1]
                X=mp.mpf(ball.mid().str(digits+5,radius=False))
        V=ab_secondary.components(z,digits)['subtotal']
        b=mp.mpf(2)/3
        d.update(V=V,minus2X=-2*X,threehalfBf=3*nlo.nf(z)/2,minus10H0=-10*d['H0']/9)
        d['base']=mp.fsum(d[k] for k in ['V','minus2X','threehalfBf','local_match','minus10H0'])
        d['u_residue']=b*(d['F0']+d['H0'])
        d['scale_slope']=-d['A']-2*b*nlo.components(z)[0]
        return d

def coefficients(N,L,K,R):
    for q in (N,L,K,R):
        if type(q)!=int or q<1:raise ValueError('positive integer indices required')
    p=ROOT/('results/rr3_%d_%d_%d_6.json'%(N,L,K))
    if p.is_file():d=json.loads(p.read_text())
    else:d=gen(N,L,K,6)
    p=ROOT/('results/v3_%d_%d_%d.json'%(N,K,R))
    if p.is_file():h=json.loads(p.read_text())['H']
    else:
        import poly_v3
        h=poly_v3.weights(4,poly_v3.polysH(N,K,R))
    return {key:d[key] for key in ('real','sub')}|dict(H=h,N=N,L=L,K=K,R=R)
def regulated(z,tab,d=None,digits=24):
    """Return a finite polynomial projection. Never use this value as the completed C."""
    with mp.workdps(max(mp.dps,digits+28+3*sum(tab[k] for k in 'NLKR'))):
        if d is None:d=fields(z,digits)
        out={k:mp.fsum(evaluate(read(v),z) for v in tab[k].values()) for k in ['real','sub','H']}
        q=tab['N']
        out['KM']=KM(z,q)
        out['contact_u']=rat(contact(q))*d['u_residue']
        out['M_reg']=out['real']-out['sub']+out['H']-out['KM']-out['contact_u']
        out['CFFf_reg']=d['base']+out['M_reg']
        return out

def physical_total(*args,**kwargs):
    raise NotImplementedError('C(z): unresolved colour channels. Use fields or regulated for partial data.')
def write():
    mp.dps=61
    tabs=[coefficients(*p) for p in [(1,1,1,1),(1,1,2,2),(1,2,2,2),(2,2,2,2)]]
    rows=[]
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        d=fields(z)
        row={'z':z,**{key:mp.nstr(d[key],25) for key in ['V','minus2X','threehalfBf','D3','H0','F0','local_match','base','u_residue','scale_slope']}}
        row['regulated']={}
        for t in tabs:
            v=regulated(z,t,d)
            row['regulated'][''.join(str(t[k]) for k in 'NLKR')]={k:mp.nstr(u,25) for k,u in v.items()}
        rows.append(row)
        print(z,row['base'],row['u_residue'],row['regulated']['2222']['M_reg'],flush=True)
    data=dict(convention='a=alpha_s/(2 pi), Born, mu=Q, open z, CF^2 TF nf stripped',
      status='Finite regulated coefficients, NOT precision estimates for the cutoff-free value',
      indices='N,L,K,R; h=6. u_residue=b*(F0+H0), base=V-2X+3Bf/2+D3-10*(F0+H0)/9.',
      scale='add log(mu^2/Q^2)*scale_slope after summation. Multiply stripped contribution by 40/9 for Nc=3,nf=5.',
      C_total=None,points=rows)
    (ROOT/'results/series3.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':write()

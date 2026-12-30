"""Combine the UV-renormalized VV with the separately computed UV, RV and RR cuts.
The nine-angle ledger uses original normalization throughout. Missing terms remain missing.
"""
import csv,json
from pathlib import Path
from mpmath import mp
from v4loop import colors,ROOT,load
def weights(N,charges):
    A=mp.mpf(N);f=mp.mpf(len(charges))/2;F=(A*A-1)/(2*A)
    S=(A*A-1)*(A*A-4)/(A*A)*sum(charges)**2/sum(t*t for t in charges)
    return dict(zip(colors,(F**3,F**2*A,F*A**2,F**2*f,F*A*f,F*f*f,S)))
def vec(x):
    if len(x)>5:raise ValueError()
    return [mp.zero]*(5-len(x))+[mp.mpf(str(t)) for t in x]
def add(*args):return [mp.fsum(v) for v in zip(*args,strict=True)]
def vector(z):
    """Unmatched V_j, one real open angle. Reuses numerical DE and quadrature."""
    import ibp_raw as r,ibp_vv as v
    from amplitude_qqg import stripped as qqg
    from amplitude_gpl import stripped as ggg
    if not 0<mp.mpf(z)<1:raise ValueError()
    s=str(z)
    with mp.workdps(40):
        p=v.angular(s,invstep=22)
        a=add(r.angular_addition(s,22),r.remainders(s,90))
        out={k:vec([*p[str(c)],u]) for k,c,u in zip(colors[:6],v.colors,a)}
        out['S']=vec([mp.mpf(str(ggg(s)))+mp.mpf(str(qqg(s)))])
    return out
def rows(name):
    with (ROOT/'results'/name).open() as f:return {r['z']:r for r in csv.DictReader(f)}
def packet():
    mp.dps=50
    old=rows('EEC_NNLO_v3.csv');bubble=rows('v4f_bare.csv')
    reg=load('v4b_uv.json')['points']
    vv=load('ibp_vv.json')['points'];fin=load('ibp_raw.json')
    jet=load('v4jet_closed.json')['points']
    branch=load('v4b_loop.json')['points']
    sing=rows('singlet3_angles.csv')
    fa={o['z']:o for o in load('v4r_summary.json')['points']}
    out={};tab=[]
    for z,s in old.items():
        zn=z[1:];p=reg[zn];q=bubble[z]
        V={c:vec([*vv[z]['coeff'][a],fin['points'][z]['total'][j]]) for j,(a,c) in enumerate(zip(fin['ordering'],colors))}
        V['S']=vec([sing[z]['VV']])
        U={c:vec(p['UV'][j]) for j,c in enumerate(colors[:-1])}
        U['S']=vec([])  # no order-a^2 singlet after C projection
        B=vec([q['RV_Fff('+str(i)+')'] for i in (-2,-1,0)])
        X=vec([q['RV_Xf('+str(i)+')'] for i in (-1,0)])
        part={'Fff':B,'FFf':[-2*x for x in X],'FAf':add(X,vec(branch[zn]['n28']['all']['FAf'])),
              'FAA':vec(branch[zn]['n28']['all']['FAA'])}
        R={'FAA':vec(jet[z]['FAA']['laurent']),'FFf':vec(jet[z]['FFf']['laurent']),
           'FAf':vec(fa[z]['all43_including_decay55'])}
        W=add(V['Fff'],U['Fff'],B)
        delta=W[-1]-mp.mpf(s['Fff_exact_eval'])
        print(z,mp.nstr(W,10),mp.nstr(delta,4),flush=True)
        assert abs(delta)<mp.mpf('3e-7') and max(map(abs,W[:4]))<mp.mpf('3e-7')
        out[z]=dict(VV=V,UV=U,RV_blocks=part,RR_blocks=R,only_complete_here=dict(Fff=W,delta=delta))
        row={k:s[k] for k in list(s)[:14]}
        row.update(Fff_recombined=mp.nstr(W[-1],17),Fff_residual_eps_m2=mp.nstr(W[2],8),
                   Fff_residual_eps_m1=mp.nstr(W[3],8),Fff_delta=mp.nstr(delta,8))
        for k in colors[:6]:row['ct_'+k+'_finite']=mp.nstr(U[k][-1],16)
        row.update(bare_RV_FAA_s34_finite=mp.nstr(part['FAA'][-1],15),
            bare_RR_FAA_decay_PP_finite=mp.nstr(R['FAA'][-1],16),bare_RR_FAf_PP92_finite=mp.nstr(R['FAf'][-1],16))
        tab.append(row)
    (ROOT/'results/v4ledger.json').write_text(json.dumps(dict(powers=[-4,-3,-2,-1,0],
        note='Only Fff is complete under this split. VV renormalized. UV 4-parton coupling, all. RV_blocks Fff full, FFf X, FAf X+s34, FAA s34. RR_blocks PP only FAA and FFf decay, FAf decay and 43 interference pairs. Not to be combined with prior matched estimates.',
        weights_SU3=weights(3,[2,-1,-1,2,-1]),points=out),default=lambda x:mp.nstr(x,30),indent=1)+'\n')
    with (ROOT/'results/EEC_NNLO_v4.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=tab[0]);w.writeheader();w.writerows(tab)
if __name__=='__main__':packet()

"""Recompute the bare VV series, compare with independent integration routes."""
from pathlib import Path
from time import perf_counter
import argparse
import json
import hashlib
import mpmath as mp
import numpy as np
import flint
from flint import ctx,arb
import v20vv as vv

def load(key):
    return json.loads((vv.ROOT/'results'/(key+'.json')).read_text(encoding='utf-8'))

def local():
    import ibp_raw
    import ibp_vv
    import v20vv_source as op
    values = op.sources()
    rows = {}
    for y,x in [('0.2','0.35'),('0.003','0.82'),('0.53','0.43')]:
        y,x = mp.mpf(y),mp.mpf(x)
        s = [y,x,1-y-x]
        old = list(ibp_vv.pole_density(*s))+list(ibp_raw.density(*s))
        arg = [mp.pi**2,mp.zeta(3),*s,*[1/v for v in s],*[1/(1-v) for v in s],*[mp.log(v) for v in s]]
        for i,j in op.RATIOS:
            den = s[j] if j<3 else s[(i+1)%3]*s[(i+2)%3]
            arg.extend(mp.polylog(n,-s[i]/den) for n in range(1,5))
        new = [mp.mpf(0)]*30
        for n,poly in enumerate(values):
            for e,q in poly.terms():
                j = n*6+op.COL_EXP.index(e[:3])
                v = mp.mpf(int(q.p))/int(q.q)
                for a,b in zip(arg,e[3:]):
                    if b:
                        v *= a**int(b)
                new[j] += (-1)**n*v
        err = max(abs(a-b) for a,b in zip(old,new))
        assert err<mp.mpf('1e-40'),err
        rows[str(y)+','+str(x)] = str(err)
    return rows

def midpoint(x):
    return mp.mpf(x.mid())

def gap(seq,old):
    return max(abs(midpoint(a)-mp.mpf(b)) for a,b in zip(seq,old,strict=True))

def vec(seq):
    return [mp.nstr(midpoint(v),38) for v in seq]

def measure(z,digits):
    t = perf_counter()
    r = vv.enclose(z,digits,details=True)
    q = r['total']
    assert q.shape==(5,7)
    assert all(x.is_zero() for x in q[:4,-1])
    assert all(x.is_zero() for x in q[0,3:])
    radius = max(x.rad() for x in q.flat)
    assert radius<arb(10)**(-digits)
    return r,dict(total=[vec(row) for row in q],operator_finite=vec(r['operator'][-1,:6]),
                  remainder=vec(r['remainder'][:6]),S_qqg=str(midpoint(r['qqg'])),S_ggg=str(midpoint(r['ggg'])),
                  max_ball_radius=radius.str(6),workdigits=r['workdigits'],N=r['order'],
                  seconds=round(perf_counter()-t,3))

def check(full=False,digits=18,stress=False):
    import ibp_three
    a = load('ibp_raw')['points']
    p = load('ibp_vv')['points']
    s = load('amplitude_qqg_angles')['points']
    s_mp = load('amplitude_qqg_mp')
    g = {mp.mpf(r['z']):r for r in load('amplitude_ggg')}
    cols = ['CF**3','CA*CF**2','CA**2*CF','CF**2*f','CA*CF*f','CF*f**2']
    path = vv.ROOT/'results'/'v20vv_gpl.json.gz'
    data = dict(parameter='b=-epsilon',powers=vv.POWERS,colors=vv.COLORS,scope='Born dz a^3 open-angle UV-renormalized IR-unsubtracted VV',
                digits=digits,sha256_gpl=hashlib.sha256(path.read_bytes()).hexdigest(),flint=flint.__version__,
                rational_functions=len(vv.archive()['coefficients']),gpl_word_count=len(vv._plans()[1]),
                max_weight=max(map(len,vv._plans()[1])),rational_terms=sum(len(row) for *_,rec in vv.archive()['rows'] for row in rec),
                local_operator_abs=local(),points={})
    points = (vv.ROOT/'data'/'nine_z.txt').read_text().split() if full else ['0.5']
    for z in points:
        r,row = measure(z,digits)
        q = r['total']
        dev = dict(ibp_vv=gap(q[:-1,:6].flat,[(-1)**i*mp.mpf(p[z]['coeff'][c][i]) for i in range(4) for c in cols]),
                   ibp_raw_operator=gap(r['operator'][-1,:6],a[z]['operator_addition']),
                   ibp_raw_remainder=gap(r['remainder'][:6],a[z]['catani_finite']),
                   ibp_raw_total=gap(q[-1,:6],a[z]['total']),
                   ggg_quadrature=gap([r['ggg']],[g[mp.mpf(z)]['quadrature104']]),
                   qqg_transport=gap([r['qqg']],[s[z]['S']['series']]))
        if z in s_mp:
            dev['qqg_mp_transport'] = gap([r['qqg']],[s_mp[z]['40dps']])
        tree = ibp_three.tree_epsilon(z)
        dev['Fff_hypergeometric'] = gap(q[2:,5],[(-1)**i*4*v/9 for i,v in enumerate(tree)])
        dev['highest_tree'] = gap(q[0,:3],[2*tree[0],2*tree[0],tree[0]/2])
        assert max(dev.values())<mp.mpf('1e-9'),(z,dev)
        assert max(dev[k] for k in ['Fff_hypergeometric','highest_tree'])<mp.mpf(10)**(-digits),(z,dev)
        assert max(dev[k] for k in ['ibp_vv','ibp_raw_operator','ggg_quadrature'])<mp.mpf('1e-17'),(z,dev)
        row['abs_deviation'] = {k:mp.nstr(v,12) for k,v in dev.items()}
        data['points'][z] = row
        print(z,row['seconds'],row['max_ball_radius'],row['abs_deviation'],flush=True)
    if stress:
        data['precision_overlap'] = {}
        for z in ('0.0001','0.5','0.9999'):
            high,row = measure(z,13)
            low = vv.enclose(z,7)
            assert all(a.overlaps(b) for a,b in zip(low.flat,high['total'].flat))
            row['low_max_radius'] = max(v.rad() for v in low.flat).str(6)
            data['precision_overlap'][z] = row
            print('overlap',z,row['seconds'],row['max_ball_radius'],row['low_max_radius'],flush=True)
    return data

if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--stress',action='store_true')
    parser.add_argument('--save',action='store_true')
    args = parser.parse_args()
    with ctx.workdps(65),mp.workdps(60):
        result = check(args.full,18,args.stress)
        if args.save:
            if not args.full:
                raise ValueError('use --full to regenerate the result table')
            (vv.ROOT/'results'/'v20vv.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')

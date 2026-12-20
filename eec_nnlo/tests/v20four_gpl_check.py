"""Pack the all-angle GPL verification data without any external fitting.
Series truncation is not included in the Arb arithmetic radii."""
from v20four_hermite import jsonload,root,Q,prod,setup,parse
from flint import arb as A,ctx
import json
ctx.dps=60
def data(s):return json.loads((root/f'results/{s}.json').read_text(encoding='utf-8'))
def points(s):
    return {float(z):t for z,t in data(s)['points'].items()}
def read(r):return [[A(t).mid()for t in a]for a in r['raw']]
def maxdiff(a,b):return max(float(abs(r-s))for x,y in zip(a,b)for r,s in zip(x,y))
def compare(g,old):
    v,w,d,e=old['raw'][6:10]
    return [float(g[i][3]-val)for i,val in enumerate([v[3]+e[3],w[3]-e[3]/2,d[3]])]
def report():
    info=jsonload('k')
    powers,n=setup(info)
    D=prod(parse(u).num for u in powers)
    d=D.discriminant(1)
    from v20four_gpl import z
    v=z.num
    assert d==-2**18*(3*v-4)**6*(3*v+1)**6*(v*v-v-1)**8*(v-2)**12*(v+1)**12*v**84*(v-1)**100
    assert n==3 and D.degrees()[1]==17
    assert sum((i-1)*parse(s).num.degrees()[1]for s,i in powers.items())==22
    assert sum(map(len,info['matrix']))==2988
    assert sum(map(len,info['weights']))==2111
    ref=points('v4b_match')
    previous=points('v4b_uv')
    direct=points('v20four')
    cases=['1_100_48','1_20_48','1_10_48','1_4_54','92','3_4_54','9_10_48','19_20_48','99_100_48']
    out=dict(scope='Born CDR b=-epsilon B4. UV uses beta0*B4/b. Digits from truncated GPL transport; arithmetic radii do not bound truncation.',
             basis=['G_F','G_A','D_q','E_0','FF','FA'],raw_powers=[-2,-1,0,1],
             UV_colors=['FFF','FFA','FAA','FFf','FAf','Fff'],UV_powers=[-3,-2,-1,0],
             alphabet_multiplicities=powers,connection=info['stats'],points={})
    for tag in cases:
        doc=data(f'v20four_transport_{tag}')
        z=float(Q(doc.get('z','1/2')))
        a=read(doc)
        assert all(w.is_finite()for v in a for w in v)
        h=[a[4],a[5],a[2]]
        table=ref[z]['tree4']
        baseline=[[A(w)*(-1)**j for j,w in enumerate(row)]for row in table]
        err=maxdiff(h,baseline)
        scaled=max(float(abs(r-s)/(1+abs(s)))for x,y in zip(h,baseline)for r,s in zip(x,y))
        d4=[float(h[i][3]+row[3])for i,row in enumerate(previous[z]['tree4'])]
        d20=compare(h,direct[z])
        uv=list(zip(*[(A(0),11*p/3,11*q/3,-4*p/3,(11*w-4*q)/3,-4*w/3)for p,q,w in zip(*h)]))
        def fmt(rows):return [[q.mid().str(25,radius=False)for q in row]for row in rows]
        t=dict(raw=fmt(a),UV=fmt(uv),vs_nlo_abs=err,vs_nlo_scaled=scaled,
               b1_minus_v4b=d4,b1_minus_v20four=d20,series=doc['n'],max_imag=doc['max_imag'])
        if z==.5:
            t['other_contour']=maxdiff(a,read(data('v20four_transport_56')))
            t['independent_2d']=maxdiff(a,read(data('v20four_uv_9_28_162_1')))
            assert t['other_contour']<1.e-17 and t['independent_2d']<1.e-9 and err<1.e-27
        print(z,err,scaled,d4,d20)
        out['points'][f'{z:.2f}']=t
    out['max_nlo_scaled']=max(w['vs_nlo_scaled']for w in out['points'].values())
    assert len(out['points'])==9 and out['max_nlo_scaled']<1.e-7
    return out
if __name__=='__main__':
    (root/'results/v20four_uv.json').write_text(json.dumps(report(),indent=1,allow_nan=False)+'\n',encoding='utf-8')

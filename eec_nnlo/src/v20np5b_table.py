"""Combine only H3 + H4 + (Qpair + fixed shift + B), in Born units."""
from v20np5 import read,root,np
from v20np5b_summary import stats
from v20np5b_tri import hard
import json
def four(z,c):
    if z==.5:
        d=read('v20virt_psummary')
        return dict(H4=d['H4'][c],source='v20virt_psummary',
                    max_cell_change=d['grid']['max_sum_cell_changes'][c],
                    latest_cell_change=d['grid']['sum_cell_changes'][-1][c],
                    latest_face_change=d['face_grid']['sum_cell_changes'][-1][c])
    name=f'v20vvrest_mom_{z}_6_4'
    d=read(name);t=read('v20virt_pedge')[str(z)]['continuum']
    e=np.array([r['edges'] for r in t])
    face=(e[-1]-np.array(d['surfaces'])).sum(0)
    return dict(H4=d['H4'][c]+face[c],source=name+' + v20virt_pedge',
                raw=d['H4'][c],plain=d['H4_plain'][c],face_shift=face[c],
                latest_face_change=float(abs(e[-1]-e[-2]).sum(0)[c]))
def qpair(z,c):
    a=[];d={}
    for tag in ('main','other'):
        v=read(f'v20np5b_qpair_{z}_{tag}')
        y=np.array([r['mean'][c] for r in v['replicas']])
        x=y[:,1]+v['control'][c]*(y[:,0]-v['reference'][c][0])
        d[tag]=stats(x)
        d[tag]['max_delta']=max(r['error'][c] for r in v['replicas'])
        d[tag]['peak']=max(r['peak'][c] for r in v['replicas'])
        a.extend(x)
    d.update(all=stats(a),shift=v['shift'][c])
    return d
def bulk(z,c):
    k=11 if z==.5 else 10
    s={};a=[];b=[]
    for tag in ('main','other'):
        d=read(f'v20np5b_c{c}_{z}_{tag}_{k}')
        s[tag]=d['full']
        s[tag]['peak']=max(abs(r['peak_value']) for r in d['replicas'])
        s[tag]['max_delta']=max(r['strict_change'] for r in d['replicas'])
        s[tag]['max_estimate']=max(r['mean_estimate'] for r in d['replicas'])
        a.extend([r['mean'] for r in d['replicas']]);b.extend([r['prefix'] for r in d['replicas']])
    s.update(all=stats(a),prefix=stats(b),columns=d['columns'],reference=d['refs'],replicas=len(a),bits=k)
    return s
def combine(z,c):
    if z==.5 and c==2:
        d=read('v20np5b_summary')['half']
        return dict(z=z,color='FAA',result=d,source='v20np5b_summary')
    h3=float(read('v20hard')['points'][str(z)]['total'][c])
    q=qpair(z,c);a=four(z,c);d=bulk(z,c)
    B=d['all']['mean'][0];err=d['all']['se'][0];pair=q['all']['mean'];e=q['all']['se']
    H5=B+pair+q['shift']
    tri=read('v20np5b_tri' if c==2 else 'v20np5b_tri_ffa')['rows']
    alt=[hard(z)*(1 if c==2 else 2)*row['constant'][1] for row in tri]
    t=dict(H3=h3,H4=a['H4'],Qpair=pair,Qpair_se=e,shift=q['shift'],H5_minus_B=pair+q['shift'],
           B=B,B_se=err,H5=H5,total=h3+a['H4']+H5,scramble_se=float(np.hypot(e,err)),
           triangle_quadrature=alt,total_split_tri=h3+a['H4']+H5+alt[-1]-d['all']['mean'][4])
    return dict(z=z,color=['FFF','FFA','FAA'][c],result=t,H4=a,Qpair=q,bulk=d)
def run(sides=True):
    items=[combine(z,c) for z in ([.25,.5,.75] if sides else [.5]) for c in (1,2)]
    out=dict(scope='CF^2 CA and CF CA^2, Born a_s^3 dz. Each matched H3,H4,H5 counted once.',
             warning='Empirical scramble errors only. No coverage of input systematics, finite precision or unobserved tails. H4 side grids are low order.',points=items)
    name='v20np5b_table' if sides else 'v20np5b_half'
    (root/f'results/{name}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    for p in items:
        t=p['result'];print(p['z'],p['color'],np.round([t[k] for k in ('H3','H4','Qpair','B','H5','total','scramble_se')],3))
    return out
if __name__=='__main__':run()

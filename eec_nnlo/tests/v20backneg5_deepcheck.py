"""Projection of the q tangent and independent triple residue with the deep sources."""
from v20backneg5_highperiod import *
from v20backneg_join import sum_rows,add
def run():
    install(845)
    paths={}
    for e in (5,-5,3):
        Y=ray(e,True)
        paths[e]=Y
    rows=json.loads((results/'v20backneg5_der2.json').read_text(encoding='utf8'))
    terms={(c,j):s.sympify(v)for t,c,j,h,v in rows['parts']if t=='B'and h==-1}
    for i in range(len(colors)):
        for n in range(-5,1):
            # Linear coefficient of the quadratic through e*[S^1]I_e, finite-difference projection.
            a=s.Symbol('a')
            y=s.Poly(s.interpolate([(e,e*Y.get((i,n,-1),0))for e,Y in paths.items()],a),a)
            assert not s.expand(y.nth(2)-terms.get((i,n),0))
    counts={}
    for u in (1,2):
        src=json.loads((results/f'v20backneg5_der{u}.json').read_text(encoding='utf8'))
        assert src['deep']
        base=json.loads((results/f'v20backneg5_{u}.json').read_text(encoding='utf8'))
        assert [v for v in src['rows']if v[2]>=0 and v[1]<0]==base['rows']
        d=sum_rows([f'_betadeep{u}',f'_boxdeep{u}',f'5_der{u}'],1)
        assert not add(d,sum_rows(['_betadeep3'],0),u-3)
        counts[u]=dict(rows=sum(n for _,n in src['count']),coefficients=len(src['rows']),q1=sum(v[2]==-1 for v in src['rows']))
    out=dict(faces=counts,three_paths=['5','-5','3'],complete_poles_unchanged=True,q_minus_1_matches_E3_through_b0=True,projection_test=True)
    print(out,flush=True)
    (results/'v20backneg5_deepcheck.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()


"""Audits of the bare RV m=4 branch. Run with src and build/lib in PYTHONPATH."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from v20backm4_sum import *
from v20backfan_raw import setup
from v16geom import supp

def audit(rows):
    raw=json.loads(gzip.decompress((results/'v20backfan_raw_RV.json.gz').read_bytes()))
    counts=Counter();central=Counter()
    for (i,r),(row,vals)in rows.items():
        i0,r0,j,c,p,E,N,edge,g=row
        assert (i,r)==(i0,r)
        e,M,V,w,s,d=raw[i]
        q=qA if c>=0 else qB
        a=[q[relabel(p,h)]for h in (5,9)]
        t=[q[relabel(p,h)]for h in (6,10)]
        sigma=min(q.values())
        P,_,_=setup('RV',e,M)
        W=np.array(V[j])
        b0=[int((np.array(supp(f))@W).min())for f in P]
        assert V[j][:2]==t
        assert b0==[1+2*sigma-sum(a),2*sigma-sum(a),sigma,-int(c>=0)],(i,r,b0)
        assert min(a0+t0 for a0,t0 in zip(a,t))==1+sigma
        assert w[j]==1 and s[j]==4 and d[j]==g
        if c>=0:
            masks=[h^N[c]for k,h in enumerate(N)if k!=c]
            assert {5,10}<=set(masks)<=set(rat)
            for h,k in combinations(masks,2):
                if bool(h&5)==bool(k&5):
                    assert (h^k).bit_count()==1
                else:
                    assert not h&k and lead[h^k]==plus(rat[h],rat[k])
            central[tuple(sorted(masks))]+=1
        counts['soft'if c>=0 else'hard',g,bool(vals)]+=1
    return counts,central

def homogeneous(z):
    # Face method gives the degree -5 of (delta+b)*M. Evaluating
    # (delta+b) at delta=-4*b requires division by -3 before comparison.
    files=sorted(results.glob('v20backrv_part_*.json'),key=lambda p:int(p.stem.split('_')[-1]))
    full=results/'v20backrv_join.json'
    if full.exists():
        path=full;limit=1016
    elif files:
        path=files[-1];limit=int(path.stem.split('_')[-1])
    else:return None
    obj=json.loads(path.read_text(encoding='utf8'))
    assert len(obj['seeds'])>=2 and not obj['missing'] and not obj['family_delta']
    K={(i,c):Q(v)/(-3)for i,r in obj['by_family']for c,m,j,v in r if m==4 and j==1 and Q(v)}
    Z={(i,c):v for (i,c,n),v in z.items()if not n and i<limit and v}
    assert K==Z,sorted(set(K.items())^set(Z.items()))[:20]
    return dict(path=path.name,limit=limit,nonzero=len(K))

def check():
    rows=assemble()
    counts,central=audit(rows)
    H,Y,prof,z,_=normalize(rows)
    assert all(not v for (c,n),v in H.items()if n==-1)
    assert not any(H[k]-v for k,v in Y.items())
    c0=R(Poly([1,4,-2,-12,9]))/(3*b**2*(1+b)**4)
    c1=R(Poly([2,8,3,-7,3,-9]))/(3*b**4*(1+b)**3)
    c2=R(Poly([12,56,77,31,15,9]))/(12*b**4*(1+b)**3)
    assert {c for(c,n),v in H.items()if v}=={0,1,2}
    for c,u in enumerate((c0,c1,c2)):
        assert not H[c,0]-u
    data=json.loads(filename('sum.json').read_text(encoding='utf8'))
    assert data['H']==coefficients(H)and data['E']==coefficients(Y)
    assert data['xi_terms']==laurent(H)and data['terms']==laurent(Y)
    return dict(axes=len(rows),families=len(set(i for i,r in rows)),
                degrees=sorted([*k,v]for k,v in counts.items()),
                masks=sorted([list(k),v]for k,v in central.items()),
                reference=homogeneous(z),first_nonzero_aggregate='FFA and FAA, b^-4')

if __name__=='__main__':
    val=check()
    print(val)
    filename('check.json').write_text(json.dumps(val,indent=1)+'\n',encoding='utf8')

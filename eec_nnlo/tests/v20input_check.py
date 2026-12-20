"""Independent input and algebra checks for the EEC beta series."""
from v20horn import *
from v20kernel import ROOT,results,colors,raw_loop,perms,edges,evalpoly
from v20input import getlines
from itertools import permutations,combinations
from unittest.mock import patch
from mpmath import mp
import json,time
def rr_input():
    from v16group_check import mod_eval,C
    T=json.loads((results/'v16group_check.json').read_text(encoding='utf8'))
    def polys():
        for e,r in getlines('RR'):
            g=defaultdict(dict)
            for c,j,m,p,q in r:
                g[c,j][tuple(map(int,m))]=Q((-1)**j*p,q)
            for (c,j),P in g.items():yield colors[c],j,e,C.from_dict(P)
    x=mod_eval(polys(),np.asarray(T['samples'],dtype=int),True)
    assert np.array_equal(x,T['symmetrized'])
    return dict(samples=T['samples'],prime=T['prime'],equal=int(x.size))
def uv_input():
    from v4b_tree import numeric
    def evaluate(p):
        P=[p[edges.index(tuple(sorted((q[i],q[j]))))] for i,j in edges]
        return P
    records=list(getlines('UV'))
    L=[]
    for bs in (Q(0),Q(7,23),Q(-1,7)):
        s=[Q(t,42)for t in (1,3,5,9,11,13)]
        A=[Q(0)]*3;B=[Q(0)]*3
        for q in permutations(range(4)):
            v=evaluate(s)
            for i,w in enumerate(numeric(v,4+2*bs)):A[i]+=w/4
            if set(q[:2])!={0,1}:continue
            for e,r in records:
                d=prod(sum(v[t]for t,(i,j)in enumerate(edges) if (m>>i)&(m>>j)&1)for m in e)
                for c,j,m,p,h in r:
                    B[c]+=Q(p,h)*bs**j*prod(x**int(t)for x,t in zip(v,m))/(4*d)
        assert A==B,(A,B)
        L.append([str(bs),list(map(str,A))])
    return L
def rv_input():
    """Use the older, independently differentiated Feynman integrand.
    Test reversal and a nontrivial routing, incl. subleading Laplacians.
    """
    import v18rv as old
    import v4moments as orig
    from v18rv_geom import orbits,perm
    mp.dps=49;stats=[]
    for src,i,choice in [('RVq',0,(0,2)),('RVq',7,(0,2)),('RVs',0,(1,3)),('RVg',414,(1,2))]:
        obj=raw_loop(src)
        c,e,M,T=obj['rows'][i]
        # Take both a quadratic loop product and a mixed shift, if present.
        ids={0}
        for j,t in enumerate(T):
            a=t[3] if len(t)==4 else t[3:]
            if a[6] or sum(a[7:])>=2:
                ids.add(j)
                if len(ids)>=2:break
        data={'rows':[[c,e,M,[T[j]for j in sorted(ids)]]],'multiplier':obj.get('multiplier',[1,1])}
        nc=colors.index(c)
        (E,N),p,rev=orbits(tuple(e),tuple(M))[choice]
        with patch.object(orig,'load',lambda _:data),patch('v20kernel.raw_loop',lambda _:data):
            ts=list(orig.terms(src))
            f=Family('RV',E,[[src,0,perms.index(p),int(rev),nc]],N)
            terms=list(f.terms())
        assert len(terms)>0
        w=[Q(2+j,9+j) for j in range(1+len(set(e))+len(M))]
        # x=1 puts both spectator orderings on the same affine section.
        w[0]=Q(1)
        v=dict(zip(sorted(set(e)),w[1:]))
        t=w[-len(M):]
        u={perm(mask,p):q for mask,q in v.items()}
        X=list(map(lambda x:mp.mpf(str(x)),[w[0],*(u[m] for m in sorted(u)),*(t[::-1]if rev else t)]))
        b=mp.mpf('.137');z=mp.mpf('.41')
        expected=mp.fsum(old.prepare(q,w,choice)(b,z)for q in ts)
        # dlog y = d rho/[rho(1-rho)], Gauss-Jacobi weight includes both endpoints.
        eta=3+2*b;d=3+4*b
        nodes,weights=mp.gauss_quadrature(26,'jacobi',d-1,eta-1)
        def value(x,w):
            r=(1+x)/2
            v=f.direct(b,z,[X[0],r/(1-r),*X[1:]],mp,terms=terms).get(nc,0)
            return v*w/r**eta/(1-r)**d/2**(eta+d-1)
        g=mp.fsum(value(x,w)for x,w in zip(nodes,weights))
        err=abs(g/expected-1)
        print('loop check',src,i,rev,len(ts),len(terms),mp.nstr(g,8),mp.nstr(expected,8),mp.nstr(err,6),flush=True)
        assert err<mp.mpf('1e-23')
        stats.append(dict(src=src,row=i,numerator_indices=sorted(ids),pair=list(choice),reverse=rev,lowered=len(ts),
                          expected=str(expected),value=str(g),relative=str(err)))
    return stats

if __name__=='__main__':
    import sys
    for k in sys.argv[1:]or ['uv','rr','rv']:
        ans=globals()[k+'_input']()
        (results/('v20check_'+k+'.json')).write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
        print(k,'passed',flush=True)

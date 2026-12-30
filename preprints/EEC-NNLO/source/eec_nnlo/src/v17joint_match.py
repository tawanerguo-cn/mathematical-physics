"""Restore the daughter Sudakov box from the gated parent box.
Outside this transfer the inner colour dipole is kept on the triple face."""
from v17joint import *
def change(b,F,N,f,ang):
    # Explicit gated triangular square and excess strip for each daughter.
    gate=strip=coherent=tagged=I=0
    for i in range(3):
        def atom(j):
            q,t,g,v=moments(b,j,True)
            return b*((F-N/2)*q+N*t/2 if i!=2 else N*g+f*v)
        for d,pair in enumerate(edges):
            c=N if 2 in pair else 2*F-N
            x=ang(d,-1);y=ang(d,d)
            a=atom(0);r=atom(1) if i in pair else a;s=atom(2) if i in pair else a
            gate+=c*s*y/3
            strip+=c*((a-r)*x-(r-s)*y/2)
            coherent+=c*a*x
            tagged+=c*r*x
    R,S=terms(b,F,N,f,ang,True)
    assert abs(R-S-gate+strip+tagged)<mp.mpf('1e-24')
    assert abs(S-coherent)<mp.mpf('1e-24')
    return [gate,strip,tagged]
def raw(z,b):
    pr=projection(z,-b)
    def ang(d,r):return pr(tuple((d==j)+(r==j)for j in range(3)))
    data=dual()*mp.matrix([change(b,*map(mp.mpf,v),ang)for v in samples])
    k=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    return [k*k*data[i,j]for j in range(3)for i in range(5)]
def angle(z):
    mp.dps=38;Z=mp.mpf(str(z))
    gate,strip,tagged=series(lambda b:raw(Z,b),20,'.014').reshape(3,5,5)
    ref=pts('v14weld')[z]
    v=(np.array(ref['external'])+ref['disjoint_soft'])*[1,-1,1,-1,1]
    w=pts('v17joint')[z]['endpoints_removed']-gate+strip
    err=max(np.max(abs(tagged-v)/(1+abs(v))),np.max(abs(tagged+w)/(1+abs(v))))
    assert err<4e-10
    print(z,err,flush=True)
    return dict(gate=gate.tolist(),strip=strip.tolist(),tagged=tagged.tolist(),max_scaled=float(err))
if __name__=='__main__':
    rows={z:angle(z) for z in pts('v17joint')}
    (root/'results/v17joint_match.json').write_text(json.dumps(dict(scope='Invariant-cut mixed endpoint-removed projection, minus gate plus strip, equals minus external and disjoint-soft integrated terms of v14weld. Internal dipole and actual phase-space remainder excluded.',variable='b=-epsilon',powers=list(range(-4,1)),colors=names,points=rows),indent=1)+'\n')

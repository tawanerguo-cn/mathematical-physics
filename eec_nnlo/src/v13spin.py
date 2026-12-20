"""Exact traceless azimuthal subtraction via the Hessian of the five-parton traces."""
from v13local import *
from v8trace import edges
@lru_cache(None)
def hessian():
    # Relabel the double denominator as s01^2. Remaining order is k,l,m.
    polys=defaultdict(lambda:C.constant(0))
    for c,E,p in five().double:
        for mask in set(E):
            if mask.bit_count()!=2 or E.count(mask)!=2:continue
            assert all((v&mask) in (0,mask) for v in E)
            for a in permutations([j for j in range(5) if mask>>j&1]):
                for b in permutations([j for j in range(5) if not mask>>j&1]):
                    u=a+b
                    den=tuple(sorted(sum(1<<l for l,j in enumerate(u) if v>>j&1)for v in E if v!=mask))
                    args=[C.gen(edges.index(tuple(sorted([u.index(i),u.index(j)]))))for i,j in edges]
                    polys[c,den]+=p.compose(*args)
    rows=[]
    for (c,d),p in polys.items():
        def diff(p,j):return p.derivative(edges.index((0,j)))-p.derivative(edges.index((1,j)))
        for k,(i,j) in enumerate(((3,3),(3,4),(4,4))):
            q=diff(diff(p,i),j).subs({0:0})
            if q:rows.append(((cols.index(c),k),d,q/2 if i==j else q))
    denom=np.array([list(d)+[0]*(4-len(d))for _,d,q in rows],int)
    masks=np.array([[m==0]+[(m>>i)&(m>>j)&1 for i,j in edges] for m in range(32)],R)
    mat=np.zeros((5,3,len(rows)),R)
    basis={m for _,d,q in rows for m,r in q.terms()}
    idx={m:i for i,m in enumerate(sorted(basis))}
    pol=np.zeros((len(rows),len(idx)),R)
    for l,((i,j),d,q) in enumerate(rows):
        mat[i,j,l]=1
        for m,r in q.terms():pol[l,idx[m]]=float(r)
    return denom,masks,mat,pol,np.array(list(idx),int).T
def term(s,i,j,k,t,x,y,H):
    l,m=[h for h in range(5) if h not in (i,j,k)]
    D=(s[i,[l,m]]-x*t[0,2:]-(1-x)*y*t[1,2:])/np.sqrt(s[i,j])
    U=np.outer(t[0,2:],t[1,2:])
    cov=x*(1-x)/H*(U+U.T-H*t[2:,2:])
    z=np.outer(D,D)-cov
    d,M,L,P,E=hessian()
    v=np.r_[R(0),x*t[0,1:],(1-x)*t[0,1:],t[1,2:],t[2,3]]
    den=np.prod((M@np.r_[R(1),v])[d],axis=1)
    a=np.einsum('ijk,k->ij',L,(P@np.prod(v[:,None]**E,axis=0))/den)
    return a@z[np.triu_indices(2)]
def spin(s):
    out=np.zeros((5,3),R)
    for i,j in combinations(range(5),2):
        for k in range(5):
            if k in (i,j):continue
            t,x,y,H=mapped(s,i,j,k)
            if y<min(t[l,m]for l,m in pairs):
                out+=np.outer(term(s,i,j,k,t,x,y,H),obs(t))/(3*s[i,j])
    return out
def run():
    p=sample()
    rows=[]
    for tag in ['coll','soft','joint']:
        for r0 in ('1e-3','1e-5','1e-7','1e-9'):
            r=R(r0)
            x,y={'coll':(R('.38'),r),'soft':(1-2*r,r),'joint':(1-r,r*r)}[tag]
            if tag=='joint' and r<1e-8:continue
            e=[];w=[]
            for phi in ('.23','.84','1.79'):
                s=inv(split(p,x,y,R(phi)))
                a=np.outer(five()(s).sum(1),obs(s))
                v=ct(s)[0];u=spin(s)
                e.append(np.max(abs((v+u-a)/a),axis=1))
                w.append(np.max(abs((v-a)/a)))
            print(tag,r0,max(w),np.max(e),flush=True)
            rows.append(dict(tag=tag,r=float(r),before=float(max(w)),after=np.max(e,axis=0).astype(float).tolist()))
    return dict(scope='Pointwise helicity-summed single limits. No azimuth averaging. Three phases, three test functions. NS only.',colors=cols,terms=str(hessian()[3].shape),rows=rows)
if __name__=='__main__':
    (root/'results/v13spin.json').write_text(json.dumps(run(),indent=1)+'\n')

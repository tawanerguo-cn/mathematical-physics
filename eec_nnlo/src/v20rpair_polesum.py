"""Assemble only verified high poles. Partial files explicitly record missing colours."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
import json,sys
from v20rpair_sum import results,colors,s,b,mellin_to_x,multiply,inverse_scale
def high(T):
    return {k:s.expand(T.get(k,s.S.Zero)) for k in range(-6,-1)}
def qfile(N):
    if N<=3:return results/'v20rpair.json'
    return results/f'v20rpair_pole{N}.json'
def combine(N):
    prior={}
    for j in range(1,N):
        T=json.loads(qfile(j).read_text(encoding='utf8'))
        prior[j]=T['powers'][str(j)]
    A0={};V={};Q0={};absent=[]
    for i,c in enumerate(colors):
        T=high({})
        if i!=5:
            p=[results/f'v20rpair_pole{N}_{i}_{s0}.json' for s0 in (0,1)]
            if not all(u.exists() for u in p):
                absent.append(c)
                continue
            for u in p:
                source=json.loads(u.read_text())
                for j in T:T[j]+=s.sympify(source[str(j)])
        A0[c]=high(T)
        assert all(c in z for z in prior.values())
        V[c]=dict(A=A0[c],X=high(multiply(T,mellin_to_x(N))))
        def pol(j,typ):
            W=V if j==N else prior[j]
            return sum(b**int(t)*s.sympify(q) for t,q in W[c][typ].items()if int(t)<=-2)
        def project(typ,choose):
            y=s.expand(sum(pol(j,typ)*choose(j)/s.factorial(N-j)for j in range(1,N+1)))
            return {k:y.coeff(b,k)for k in T}
        V[c]['Z']=project('A',lambda j:s.rf(j+2*b,N-j))
        Q0[c]=high(multiply(project('X',lambda j:s.ff(3+4*b,N-j)),inverse_scale()))
    out=dict(cut='RR',m=2,scheme='a^3, Born, b=-epsilon, mu=Q',
             poles=[-6,-5,-4,-3,-2],missing=absent,complete=not absent,
             powers={str(N):V},Q={str(N-3):Q0})
    path=qfile(N)
    if absent:path=path.with_stem(path.stem+'_partial')
    path.write_text(json.dumps(out,default=str,indent=2)+'\n',encoding='utf8')
    print(path.name,'missing',absent)
    for c,d in V.items():print(c,d['Z'])
    return out
if __name__=='__main__':
    N=int(sys.argv[1]);assert N>=4
    combine(N)

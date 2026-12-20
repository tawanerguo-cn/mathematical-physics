"""Exact colour reconstruction and the group-68 coverage ledger."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20rfp68 import *
from hashlib import sha256
from collections import Counter


def collect():
    pending=[(c,n,j)for c,n in jobs for j in (0,1)if not checkpt(c,n,j).exists()]
    if pending:
        status('missing',pending)
        return
    stats=Counter()
    with gzip.open(origin,'rt',encoding='utf8')as fp:
        for line in fp:
            c,X,v,d,t=json.loads(line)
            stats[c,X[0]]+=1
            assert c in (0,1,2,6)and -2<=X[0]<=0
    assert set(stats)==set(jobs)|{(2,-2),(2,-1)}
    assert not raw(2,-1)
    D=defaultdict(int)
    parts=[];profiles=[]
    for c,n in jobs:
        for j in (0,1):
            V,P=read(checkpt(c,n,j))
            parts.append(dict(c=c,n=n,pair=[j,4-j],values=V))
            profiles.append([c,n,j,P])
            if (c,n)in ((1,-2),(6,-1)):assert not V
            for i,u in V.items():
                f=s.sympify(u)
                assert not f.free_symbols and not f.atoms(s.Float)
                assert -7<=int(i)<=0
                D[c,n,int(i)]+=f
    # The third computed column is FAA + FFF/4 + FFA/2.
    for n in (-2,-1,0):
        for i in range(-7,1):
            D[2,n,i]-=D[0,n,i]*s.Rational(1,4)+D[1,n,i]*s.Rational(1,2)
    terms=[[colors[c],n,0,i,str(u)]for (c,n,i),q in sorted(D.items())if (u:=s.expand(q))]
    assert not any(t[1]<-1 for t in terms)
    basis=['FFF','FFA','FAA+FFF/4+FFA/2','FFf','FAf','Fff','S']
    obj=dict(N=N,E=E,plan=plans,ids=ids,limit=0,terms=terms,profiles=profiles,
             profile_basis=basis,
             description='Bare RV00. Profiles use reflected face pairs (i,4-i). '
                         'A profile with orders uses two five-axis triangles in place of the six-axis plan. '
                         'The terms array uses physical colour columns.')
    if final.exists():assert read(final)['terms']==terms
    else:save(final,obj)
    save(results/'v20rfp68_ledger.json',dict(source_sha256=sha256(origin.read_bytes()).hexdigest(),
        groups=ids,records=sum(stats.values()),counts=[[c,m,n]for(c,m),n in sorted(stats.items())],
        basis=basis,checked_zero_residual_column_through_minus_one=True,parts=parts,terms=terms))
    status('finished',len(ids),len(terms),sum(stats.values()))
    for c,n,_,i,q in terms:
        if not i:print(c,n,float(s.N(s.sympify(q),17)))


if __name__=='__main__':collect()

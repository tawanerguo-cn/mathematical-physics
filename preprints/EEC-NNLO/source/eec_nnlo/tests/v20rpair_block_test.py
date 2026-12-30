"""Check the fixed-depth Pochhammer formula on both Laplace simplices."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_block import *
from v20rpair_compact import encoded
def action(T,sev):
    U=encoded(T)
    with contextlib.redirect_stdout(None):
        for e in chain(sev):
            U=Euler(e).run(U)
        y=small(sev).contract(U)
    return {k-3:v for k,v in y.items()if k>=-3}
def sample():
    A=load(2)
    data={}
    for sev in (0,1):
        source=A[3,bool(sev)]
        a1=sorted(source,key=lambda k:(sum(abs(t)for t in k),k))
        # Include endpoints, several mixed supports and the highest order.
        sel=a1[::max(1,len(a1)//11)]+[a1[-1]]
        W={k:source[k]for k in sel}
        T,n=collapse(W,sev)
        D=project(W,sev)
        v=action(T,sev);u=action(D,sev)
        assert all(s.expand(x-u[k])==0 for k,x in v.items())
        data[str(4+sev)]=dict(size=len(W),blocks=n,forms=len(T),value=v)
    return data
if __name__=='__main__':
    q=sample()
    (results/'v20rpair_block_test.json').write_text(json.dumps(q,indent=2,default=str)+'\n',encoding='utf8')
    print(q)

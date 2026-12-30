"""Check more singular integer powers at leading homogeneous order."""
from v20backrv_lead import *
from fractions import Fraction
def check(n):
    assert n in (-2,-3)
    S=degrees('RV');tot=Counter();failed=[];out=[defaultdict(Q),defaultdict(Q)]
    for obj in leadstream(n=n):
        i,d,r,A,cols,R=parts(obj)
        f,V=mfamily('RV',i);s=np.array(S[i][1]);tot[d]+=1
        ans=pack(obj,V,s)
        if ans is None:failed.append([i,d,r]);continue
        if not any(ans[1]):continue
        assert d==6,(i,d,r)
        W=weight(V,s,r,cols,Pull(V,f.P),1,d)
        for idx,K in enumerate(ans[1]):
            for (c,j),v in K.items():
                assert not j
                for (m,l),x in partial(W).items():out[idx][c,int(m),l]+=v*x
    assert not failed
    assert all(not any(x.values())for x in out),out
    print(n,tot)
    return dict(n=n,nonempty=tot,failed=failed,zero=True)
if __name__=='__main__':
    guard(880)
    filename('lower.json').write_text(json.dumps([check(n)for n in (-3,-2)],indent=1)+'\n',encoding='utf8')

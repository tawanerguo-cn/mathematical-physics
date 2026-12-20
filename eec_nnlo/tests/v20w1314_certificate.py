"""Read back and verify the archived lifts, without solving any linear systems."""
from v20rfseven_guard import install
if __name__=='__main__':install(855)
from v20w1314_local import local_checks,stored_n1,results
from v20w1314_lift import mv,fold,Pi,reach,vstack,sub,M
import json
import numpy as np

def test_archive():
    report=json.loads((results/'v20w1314.json').read_text(encoding='utf8'))
    assert local_checks()==report['one_beam_successive_resultants']
    data=fold()
    labels,den,out=data
    assert len(labels)==14
    assert report['labels']==[dict(weight=k,monomial=str(m),denominator=d)
                              for (k,m),d in zip(labels,den)]
    J,X,Z,N,A=out[:5]
    for k in range(1,6):
        item=report['certificate'][str(k)]
        ids=[j for j,(n,m)in enumerate(labels)if n==k]
        if k<=2:
            assert item['projection_zero']
            W=Pi
        else:
            rows=list(reach(k,True))
            W=vstack([R for d,w,R in rows],format='csr')
            assert item['rows']==W.shape[0]
            for d,w,R in rows:
                if w and w[-1]in (3,4):
                    assert not mv(R,A[:,ids]).any()
        assert not mv(W,J[:,ids]).any()
        B=N[:,ids]
        for _ in range(6):
            assert not mv(W,B).any()
            B=mv(M[0],B)
        assert not B.any()
        for i,Y in enumerate((X,Z),1):
            rhs=mv(W,Y[:,ids])
            if k<=2:
                assert not rhs.any()
                continue
            rec=item[str(i)]
            C=np.zeros((882,len(ids)),dtype=object)
            for j,col in enumerate(rec['lift']):
                for r,v in col:
                    assert not C[r,j] and type(v)==int and v
                    C[r,j]=v
            assert rec['nonzero']==(C!=0).sum(0).tolist()
            assert all(v>0 for v in rec['scale'])
            assert not mv(sub(i),C).any()
            assert not (mv(W,C)-rhs*np.array(rec['scale'],dtype=object)).any()
    assert stored_n1(data)==report['separate_N1_regression']
    print('all 14 alternating monomials and the stored N=1 regression verified')
if __name__=='__main__':test_archive()

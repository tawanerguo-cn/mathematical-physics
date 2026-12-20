"""Diagnostic angular periods for detector 02. Use v20jric_det1 for the answer."""
from v20jric_lastbnd import *
from v20jric_rend import endH,saveH
def Vtable(j):
    path=results/f'v20jric_last_K{j}.json'
    if path.exists():
        return tuple(tuple(map(s.sympify,x))for x in json.loads(path.read_text(encoding='utf8')))
    A,V=vboundary(j)
    print('boundary checked',j,flush=True)
    _,_,U,F=vlift(j)
    data=endH(j,6,True,(A,V,U,F,6))
    path.write_text(json.dumps([list(map(str,row))for row in data],separators=(',',':'))+'\n',encoding='utf8')
    return data
def individual(tag,j):
    data=json.loads(vpath(tag,j).read_text(encoding='utf8'))
    assert data['valuation']>=1 or tag=='v' and data['valuation']==0
    K=Vtable(j)if tag in ('v','z')else (saveH(j,6)if tag=='r'else kernel6(j))
    res=[[]for _ in range(8)]
    for i,g,V in data['rows']:
        A=reg(tuple(g))
        for k,w in enumerate(V):
            v=s.Rational(w)
            if not v:continue
            if k==0:
                assert tag=='v' and g==[-9,-9,-45,-33,-189]
                continue
            for q in range(8-k):res[k+q].append(v*sum(A[u]*K[q-u][i]for u in range(q+1)))
    if data['valuation']==0:
        p=results/'v20jric_last_seven_projection.json'
        C=list(map(s.sympify,json.loads(p.read_text(encoding='utf8'))))
        assert len(C)==8 and not C[0]
        A=reg((-9,-9,-45,-33,-189))
        for q in range(8):res[q].append(sum(A[u]*C[q-u]for u in range(min(q,6)+1)))
    out=[s.expand(s.Add(*v))for v in res]
    print(tag,j,[str(s.N(v,8))for v in out],flush=True)
    return out
def run():
    C={str(tag)+str(j):individual(tag,j)for tag,j in [('z',2),('v',1),(0,2),(0,1),('r',1)]}
    D={k-6:s.expand(sum(row))for k,row in enumerate(zip(*C.values()))}
    assert all(str(x).startswith('G')for v in D.values()for x in v.free_symbols)
    (results/'v20jric_last_det1_parts.json').write_text(json.dumps(C,indent=1,default=str)+'\n',encoding='utf8')
    (results/'v20jric_last_det1_angular.json').write_text(json.dumps(D,indent=1,default=str)+'\n',encoding='utf8')
    print(D,flush=True)
if __name__=='__main__':run()

"""Exact terminal period projection of RR four-cluster square sectors."""
from v20rfguard import guard
if __name__=='__main__':guard(700)
from v20rfring import Square
from v20rayform import *
from v20jetone_exact import periods
from v20jetdbl_general_prepare import roots
from v20input import results
import sympy as sy
import json,sys,time

def setup(j,sec=0,N=6):
    order=(2,0,3,7,6,8)if j==3 else (2,7,0,3,6,8)
    if sec:order=order[:-2]+(8,6)
    S=Square((15,),(j,),sec,False,1)
    D=S.D;Z=MZV(N);C=Z.base
    stages=[]
    for i,k in enumerate(order):
        L=Stage(D,order[i:])
        stages.append(L)
        if i==5:break
        D,C=L.advance(C,Z)
    assert roots(L)==(0,-1,Q(-1,2))
    return S,Z,C,stages

@lru_cache(None)
def G(N):
    if N==7:
        from v20jric_seven import word,path
        assert path.is_file()
        return word
    return periods(N)

def anti(Z,C,L,N):
    """Columns mapping final three b-normalized dlogs to alternating constants."""
    H=G(N)
    M=L.M[0],-sum(L.M,zero(L.n)),L.M[2]
    cs=[[i for i,w in enumerate(Z.w)if w<=N-k]for k in range(N+1)]
    tr=defaultdict(lambda:zero(L.n,3))
    def visit(T,k,w):
        if not T:return
        for j,r in enumerate((0,1,-1)):
            word=(r,)+w
            h=H(word)
            if h:
                for h0,b in enumerate(cs[k]):
                    for t in sy.Add.make_args(sy.expand(h*Z.basis[b])):
                        v,u=t.as_coeff_Mul()
                        if u in Z.basis:continue
                        A=tr[k+Z.w[b],str(u)]
                        for i in range(L.n):
                            if T[i,h0]:A[i,j]+=Q(str(v))*T[i,h0]
            if k<N:visit(M[j]*columns(T,cs[k+1]),k+1,word)
    visit(columns(C,cs[1]),1,())
    out={}
    for (k,u),V in tr.items():
        v=[columns(V,[i])for i in range(3)]
        Y=[v[0]-v[1],-v[1],v[2]-v[1]]
        w=sum((A*W for A,W in zip(L.M,Y)),zero(L.n,1))
        q=L.D1*w
        val=join(*[a-q for a in Y],*([L.P1*w]if L.r1 else []))
        if val:out[k,u]=val
    return out

def make(j,N,sec=0):
    S,Z,C,T=setup(j,sec,N)
    L=T[-1]
    print(j,sec,L.n,L.dim,flush=True)
    A=anti(Z,C,L,N)
    print('bad',[(k,sum(bool(x[0])for x in w.tolist())) for k,w in A.items()],flush=True)
    print('ranks',[(k,join(*(w.transpose()for (l,u),w in A.items()if l<=k)).rank())for k in range(1,N+1)if any(l<=k for l,u in A)],flush=True)
    path=results/f'v20rfperiods_{j}_{sec}_{N}.json'
    path.write_text(json.dumps([[k,u,[str(x[0])for x in w.tolist()]]for (k,u),w in A.items()],separators=(',',':'))+'\n',encoding='utf8')
    return A
if __name__=='__main__':
    for j in (3,12):
        for sec in (0,1):make(j,int(sys.argv[1]),sec)

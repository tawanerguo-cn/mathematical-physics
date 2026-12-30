"""Check the entire 64-vector transport and four independent beta moments."""
from v20jetF_exact import *
from v20jetF_reduce import reduce_once,S,ctx
from v20jetpair_exact import beta

def run():
    G=periods(N)
    R=transport(G)
    ctx.cap=7
    cases=[(0,0,0,0,0),(-1,-1,-1,-1,0),(1,2,-1,0,1),(0,-1,1,2,-1)]
    tab={}
    refs={}
    for key in cases:
        i,j,k,m,t=key
        # x0*x1 prod x_i^(b+X_i) C01^(-3b) (x0+x1)^t.
        y=4+i+j+m+t
        K=4+i+j+k+t,y,0,m,0,-3-j-m-t,0,k,0,-3-i-k-t,t
        tab[key,0,K]=S([(-1)**(y%2)])
        refs[key]=mul(beta((2+i,4),(2+j,4)),beta((1+k,1),(1+m,1)),
                      beta((4+i+j+t,5),(2+k+m,2)))
    for l,L in enumerate(systems()):tab=reduce_once(l,L,tab)
    sums=defaultdict(lambda:[O]*(N+1))
    for (key,index,K),v in tab.items():
        a,c=divmod(index,64)
        for j in range(N+1):
            for k in range(j+1):sums[key][j]+=R[a][k][c]*v[j-k]
    for key,V in refs.items():
        for j,x in enumerate(V):
            assert encode(x)==sums[key][j],(key,j,x,decode(sums[key][j]))
    print('exact beta controls',len(sums))
    return dict(weight=N,boundary_coefficients=64*(N+1),crosscheck='q=1 to q=0 transport versus hard, q and q^2 regions',
                beta_tests=cases,beta_coefficients=len(cases)*(N+1),exact=True)

if __name__=='__main__':
    result=run()
    (results/'v20jetF_path.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')

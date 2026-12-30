"""Optional localization check on subsets of cut 2 FFF with negative propagator powers."""
from v20rfourp_spin import *
def primary(src,j,E):
    with contextlib.redirect_stdout(io.StringIO()):
        W=weights(2,j,src)
        Z=grouped(2,E,grouped(1,E,first(E,W),False),False)
    rows=[[a,g,list(map(str,v.coeffs()))]for (p,a,g),v in Z.items()if v.length()]
    return contract(j,rows)
def main():
    guard(900)
    st=time.monotonic()
    for j in (2,1):
        U,T,ini=spin.provider2(j)
        K=moments(*T,moments(U[0],U[1],ini));eu=Extended(U,T);E=Fast(j)
        D=read(2,'FFF',j);S=defaultdict(dict)
        for k,t in D.items():
            p,x,y,v,f,q,g,nu,eta,A=k
            S[g,min(0,f),min(1,x)][k]=t
        for key,sub in sorted(S.items()):
            L=convolution('FFF',j,source=sub);w=contribution(K,reduce2(eu,L))
            z=primary(sub,j,E)
            diff=[s.expand(w[k]-z[k])for k in z]
            print(j,key,len(sub),len(L),diff[:4],all(not k for k in diff),round(time.monotonic()-st,2),flush=True)
            assert not any(diff),(j,key,diff)
if __name__=='__main__':main()
